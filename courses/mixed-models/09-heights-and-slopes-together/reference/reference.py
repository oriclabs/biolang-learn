"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings

import statsmodels.formula.api as smf

warnings.simplefilter("ignore")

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


def cloud(height, slope, r, file):
    """The persons as points, and the ellipse that holds 90 of 100 pairs with this correlation."""
    angle = np.linspace(0, 2 * np.pi, 101)
    k = np.sqrt(-2 * np.log(0.1))
    fig, ax = figure()
    ax.plot(k * sds[0] * np.cos(angle), k * sds[1] * (r * np.cos(angle) + np.sqrt(1 - r**2) * np.sin(angle)), color="#888888")
    ax.plot(height, slope, "ko", markersize=4)
    ax.set(xlabel="height, seconds from the average", ylabel="slope, seconds a week")
    save(fig, file)


# Who gets better at planking?
planks = pd.read_csv("data/planking.csv")
fig, ax = figure()
for _, own in planks.groupby("subject"):
    ax.plot(own["week"], own["plank_time"], color="black", alpha=0.4, linewidth=1)
ax.set(xlabel="week", ylabel="seconds")
save(fig, "planks.svg")
model = mixed("plank_time ~ week", planks, "subject", "1 + week")
print(model.summary())

# What would we expect if heights and slopes were independent?
G = np.asarray(model.cov_re)
sds = np.sqrt(np.diag(G))
r = G[0, 1] / sds.prod()
rng = np.random.default_rng(13)
cloud(rng.normal(0, sds[0], 45), rng.normal(0, sds[1], 45), 0, "independent.svg")

# What do we see?
persons = pd.DataFrame(model.random_effects).T
cloud(persons.iloc[:, 0], persons.iloc[:, 1], r, "together.svg")
print(r, np.corrcoef(persons.T)[0, 1])

# What are the three numbers for?
week = np.arange(11)
apart = pd.DataFrame({"week": week, "sd": np.sqrt(G[0, 0] + 2 * week * G[0, 1] + week**2 * G[1, 1])})
print(apart)
fig, ax = figure()
ax.plot(apart["week"], apart["sd"], "k-o", markersize=4)
ax.set(xlabel="week", ylabel="how much persons differ (seconds)")
save(fig, "apart.svg")

# May the correlation be left out?
apart_model = mixed("plank_time ~ week", planks, "subject", "1", {"week": "0 + week"})
print(apart_model.summary())
loose = pd.DataFrame(apart_model.random_effects).T
pd.concat([fixed_of("together", model), fixed_of("independent", apart_model)]).to_csv("fixed.csv", index=False)
pd.concat([spread_of("together", model, ["subject", "subject/week"]), spread_of("independent", apart_model, ["subject", "subject/week"])]).to_csv("spread.csv", index=False)
pd.DataFrame({
    "what": ["correlation in the model", "of the 45 persons", "of the 45 persons, left out of the model", "criterion, together", "criterion, independent"],
    "value": [r, np.corrcoef(persons.T)[0, 1], np.corrcoef(loose.T)[0, 1], -2 * model.llf, -2 * apart_model.llf],
}).to_csv("summary.csv", index=False)
apart.to_csv("apart.csv", index=False)

# Why do some digits differ from the course?
print(f"criterion without the correlation: {-2 * apart_model.llf:.6f}")

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
