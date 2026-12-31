"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings

import statsmodels.formula.api as smf

warnings.simplefilter("ignore")
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def mixed(formula, rows, groups, slopes="1", parts=None, reml=True):
    """A mixed model, fitted again from where it stopped until it no longer gets better."""
    model = smf.mixedlm(formula, rows, groups=groups, re_formula=slopes, vc_formula=parts)
    m = model.fit(reml=reml, method=["bfgs", "nm"])
    for _ in range(6):
        again = model.fit(reml=reml, start_params=m.params_object, method="nm", maxiter=4000)
        done, m = again.llf - m.llf < 1e-9, again if again.llf >= m.llf else m
        if done:
            break
    return m


def fixed_of(what, m):
    names = [n.replace("[T.", "").replace("]", "").replace("Intercept", "(Intercept)") for n in m.fe_params.index]
    return pd.DataFrame({"term": [f"{what}: {n}" for n in names], "estimate": m.fe_params.values, "error": m.bse_fe.values, "t": (m.fe_params / m.bse_fe).values})


def spread_of(what, m, names):
    """The variances under the given names: those of the groups, of the parts, and what is left."""
    v = np.concatenate([np.diag(np.asarray(m.cov_re)) if m.k_re else [], m.vcomp, [m.scale]])
    return pd.DataFrame({"term": [f"{what}: {n}" for n in [*names, "Residual"]], "variance": v, "sd": np.sqrt(v)})


def fit_row(what, m):
    return {"model": what, "n": int(m.nobs), "criterion": -2 * m.llf}


def compare(what, large, small, df):
    """The likelihood ratio test of a model against a smaller one, both fitted by maximum likelihood."""
    chi2 = max(0, 2 * (large.llf - small.llf))
    return {"test": what, "chi2": chi2, "df": df, "p": stats.chi2.sf(chi2, df)}


def groups_of(what, **columns):
    return [{"group": f"{what}: {name.replace('__', ':')}", "levels": values.nunique()} for name, values in columns.items()]


# Which groups sit inside which?
health = pd.read_csv("data/health.csv")
print(health.groupby("doctor")[["hospital", "treatment"]].nunique().max(), health.groupby("hospital")["doctor"].nunique().max())
fig, axes = figure(7.6, 2.8, ncols=5, sharey=True)
for ax, (name, own) in zip(axes, health.groupby("hospital")):
    for color, (kind, rows) in zip(COLORS, own.groupby("treatment")):
        ax.plot(rows["doctor"], rows["outcome"], "o", color=color, markersize=2, label=kind)
    ax.set_title(name, fontsize=9)
    ax.tick_params(axis="x", labelsize=7)
axes[0].set_ylabel("outcome")
axes[-1].legend(fontsize=7)
save(fig, "health.svg")

# How is a model with three levels written?
health_model = mixed("outcome ~ treatment", health, "hospital", "1", {"doctor": "0 + C(doctor)"})
print(health_model.summary())

# Where may a slope differ?
print("statsmodels has no random slope with a correlation at the second level; see the R program")

# What if names repeat?
paste = pd.read_csv("data/Pastes.csv")
paste["unique_cask"] = paste["batch"] + "_" + paste["cask"]
right = mixed("strength ~ 1", paste, "batch", "1", {"cask": "0 + C(unique_cask)"})
wrong = mixed("strength ~ 1", paste.assign(all=1), "all", "0", {"batch": "0 + C(batch)", "cask": "0 + C(cask)"})
print(right.summary())
print(wrong.summary())
fig, ax = figure(6.4)
for name, own in paste.groupby("batch"):
    ax.plot(own["unique_cask"], own["strength"], "o", label=name)
ax.tick_params(axis="x", rotation=90, labelsize=8)
ax.set(xlabel="unique_cask", ylabel="strength")
save(fig, "pastes.svg")

# Does the recipe of a cake matter?
cake = pd.read_csv("data/cake.csv")
cake["batch"] = cake["recipe"] + cake["replicate"].astype(str)


def ml(formula):
    return mixed(formula, cake, "batch", reml=False)


whole = ml("angle ~ recipe * C(temperature)")
tests = pd.DataFrame([
    compare("cake: without batches", whole, smf.ols("angle ~ recipe * C(temperature)", cake).fit(), 1), compare("cake: without interaction", whole, ml("angle ~ recipe + C(temperature)"), 10),
    compare("cake: without temperature", whole, ml("angle ~ recipe"), 15), compare("cake: without recipe", whole, ml("angle ~ C(temperature)"), 12),
])
print(tests)
heat = mixed("angle ~ C(temperature)", cake, "batch").fittedvalues
fig, ax = figure()
ax.plot(cake["temperature"].astype(str), cake["angle"], "ko", alpha=0.7, markersize=4)
for _, own in cake.groupby("batch"):
    ax.plot(own["temperature"].astype(str), heat[own.index], color="black", alpha=0.5, linewidth=1)
ax.set(xlabel="temperature", ylabel="angle")
save(fig, "cake.svg")
shapes = np.array([[-5, -3, -1, 1, 3, 5], [5, -1, -4, -4, -1, 5], [-5, 7, 4, -4, -7, 5], [1, -3, 2, 2, -3, 1], [-1, 5, -10, 10, -5, 1]], float)
for k, shape in enumerate(shapes / np.sqrt((shapes**2).sum(axis=1, keepdims=True))):
    cake[f"t{k + 1}"] = shape[(cake["temp"] - 175) // 10]
baked = mixed("angle ~ recipe * (t1 + t2 + t3 + t4 + t5)", cake, "batch")
print(baked.summary())

# How long are the fibres?
fibres = pd.read_csv("data/parallel.csv")
plain = mixed("length ~ depth", fibres, "cat", "1", {"slice": "0 + C(slice)"})
print(plain.summary())
fig, ax = figure()
for color, (cat, own) in zip([*COLORS, "#4a3aa7", "#d03b3b"], fibres.groupby("cat")):
    ax.plot(own["depth"], own["length"], "o", color=color, alpha=0.6, markersize=4, label=f"cat {cat}")
    ends = np.array([own["depth"].min(), own["depth"].max()])
    ax.plot(ends, plain.fe_params["Intercept"] + plain.random_effects[cat].iloc[0] + plain.fe_params["depth"] * ends, color=color)
ax.set(xlabel="depth", ylabel="length")
ax.legend(fontsize=7)
save(fig, "fibres.svg")
pd.concat([fixed_of("health", health_model), fixed_of("paste, wrong", wrong), fixed_of("paste", right), fixed_of("cake", baked), fixed_of("fibres", plain)]).to_csv("fixed.csv", index=False)
pd.concat([
    spread_of("health", health_model, ["hospital", "doctor"]), spread_of("paste, wrong", wrong, ["batch", "cask"]), spread_of("paste", right, ["batch", "unique_cask"]),
    spread_of("cake", baked, ["batch"]), spread_of("fibres", plain, ["cat", "cat:slice"]),
]).to_csv("spread.csv", index=False)
pd.DataFrame([
    *groups_of("health", doctor=health["doctor"], hospital=health["hospital"]), *groups_of("paste, wrong", batch=paste["batch"], cask=paste["cask"]),
    *groups_of("paste", batch=paste["batch"], unique_cask=paste["unique_cask"]), *groups_of("cake", batch=cake["batch"]),
    *groups_of("fibres", cat=fibres["cat"], cat__slice=fibres["cat"].astype(str) + ":" + fibres["slice"].astype(str)),
]).to_csv("groups.csv", index=False)
tests.to_csv("tests.csv", index=False)

# Why do some digits differ from the course?
print(f"criterion of the hospital model: {-2 * health_model.llf:.7f}, AIC of the cake model: {-2 * whole.llf + 2 * 20:.6f}")

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
