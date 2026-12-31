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


def errors(m):
    """The errors by the usual formula; statsmodels' own come from the curvature over all parameters at once."""
    told = 0
    for x, z in zip(m.model.exog_li, m.model.exog_re_li):
        told = told + x.T @ np.linalg.solve(z @ np.asarray(m.cov_re) @ z.T + m.scale * np.eye(len(x)), x)
    return np.sqrt(np.diag(np.linalg.inv(told)))


def fixed_of(what, m):
    names = [n.replace("[T.", "").replace("]", "").replace("Intercept", "(Intercept)") for n in m.fe_params.index]
    return pd.DataFrame({"term": [f"{what}: {n}" for n in names], "estimate": m.fe_params.values, "error": errors(m), "t": m.fe_params.values / errors(m)})


def spread_of(what, m, names):
    """The variances under the given names: those of the groups, of the parts, and what is left."""
    v = np.concatenate([np.diag(np.asarray(m.cov_re)) if m.k_re else [], m.vcomp, [m.scale]])
    return pd.DataFrame({"term": [f"{what}: {n}" for n in [*names, "Residual"]], "variance": v, "sd": np.sqrt(v)})


def fit_row(what, m):
    return {"model": what, "n": int(m.nobs), "criterion": -2 * m.llf}


def by_scales(ax, rows, lines=None, size=5):
    for color, (name, own) in zip(COLORS, rows.groupby("scales")):
        ax.plot(own["wingspan"], own["intelligence"], "o", color=color, label=name, markersize=size)
        if lines is not None:
            own = own.sort_values("wingspan")
            ax.plot(own["wingspan"], lines[own.index], color=color)


def mountains(lines, file):
    fig, axes = figure(7.6, 2.6, ncols=5, sharex=True, sharey=True)
    for ax, (name, own) in zip(axes, dragons.groupby("mountain")):
        by_scales(ax, own, lines, 2)
        ax.set_title(name, fontsize=9)
    fig.supxlabel("wingspan")
    fig.supylabel("intelligence")
    save(fig, file)


# Which fields and varieties were there?
fields = pd.read_csv("data/irrigation.csv").rename(columns={"yield": "crop"})
harvest = mixed("crop ~ irrigation * variety", fields, "field")
print(harvest.summary())
fig, ax = figure()
for color, (name, own) in zip(COLORS, fields.groupby("variety")):
    ax.plot(own["irrigation"], own["crop"], "^", color=color, label=f"{name}, observed")
    ax.plot(own["irrigation"], harvest.fittedvalues[own.index], "o", color=color, label=f"{name}, expected")
ax.set(xlabel="irrigation", ylabel="yield")
ax.legend(fontsize=7)
save(fig, "harvest.svg")

# Do dragons with long wings know more?
dragons = pd.read_csv("data/dragons.csv")
fig, ax = figure()
by_scales(ax, dragons)
ax.set(xlabel="wingspan", ylabel="intelligence")
ax.legend(title="scales")
save(fig, "dragons.svg")
mountains(None, "mountains.svg")

# Which effects are fixed, and which are random?
model = mixed("intelligence ~ wingspan * scales", dragons, "mountain", "1 + wingspan")
print(model.summary())
print(pd.DataFrame(model.random_effects).T)

# What do its lines look like?
mountains(model.fittedvalues, "lines.svg")

# May everything be random?
print("statsmodels does not find the best fit of this model; see the R program")

# What if the group is only there to be counted?
solutions = pd.read_csv("data/solutions.csv")
dissolve = mixed("dissolve ~ solute", solutions, "solvent")
print(dissolve.summary())
fig, ax = figure()
kinds = sorted(solutions["solvent"].unique())
for color, (name, own) in zip(COLORS, solutions.groupby("solute")):
    place = own["solvent"].map(kinds.index)
    ax.plot(place + np.random.default_rng(1).uniform(-0.1, 0.1, len(own)), own["dissolve"], "o", color=color, label=name)
    line = dissolve.fittedvalues[own.index].groupby(place).first()
    ax.plot(line.index, line.values, color=color)
ax.set(xlabel="solvent", ylabel="dissolve", xticks=range(len(kinds)), xticklabels=kinds)
ax.legend(title="solute")
save(fig, "solutions.svg")
pd.concat([fixed_of("fields", harvest), fixed_of("dragons", model), fixed_of("solutions", dissolve)]).to_csv("fixed.csv", index=False)
pd.concat([spread_of("fields", harvest, ["field"]), spread_of("dragons", model, ["mountain", "mountain/wingspan"]), spread_of("solutions", dissolve, ["solvent"])]).to_csv("spread.csv", index=False)
pd.DataFrame([fit_row("fields", harvest), fit_row("dragons", model), fit_row("solutions", dissolve)]).to_csv("fits.csv", index=False)

# Why do some digits differ from the course?
print(f"criterion of the dragon model: {-2 * model.llf:.6f}")

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
