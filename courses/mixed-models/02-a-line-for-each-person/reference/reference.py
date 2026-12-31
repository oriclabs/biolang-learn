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


def panels(lines, file):
    fig, axes = figure(7.6, 4.6, nrows=3, ncols=6, sharex=True, sharey=True)
    for ax, (name, own) in zip(axes.flat, sleep.groupby("Subject")):
        ax.plot(own["Days"], own["Reaction"], "k.", markersize=4)
        for color, values in lines:
            ax.plot(own["Days"], values[own.index], color=color)
        ax.set_title(name, fontsize=9)
    fig.supxlabel("Days")
    fig.supylabel("Reaction")
    save(fig, file)


def together(values, color, file):
    fig, ax = figure()
    ax.plot(sleep["Days"], sleep["Reaction"], "k.")
    for _, own in sleep.groupby("Subject"):
        ax.plot(own["Days"], values[own.index], color=color, linewidth=1)
    ax.set(xlabel="Days", ylabel="Reaction")
    return fig, ax, file


# What do the measurements look like?
sleep = pd.read_csv("data/sleepstudy.csv")
overall = smf.ols("Reaction ~ Days", sleep).fit()
fig, ax, file = together(overall.fittedvalues, "#2a78d6", "sleep.svg")
save(fig, file)
print(overall.params, overall.bse)

# What if every person has a height of their own?
heights = mixed("Reaction ~ Days", sleep, "Subject")
print(heights.summary())
panels([("black", overall.fittedvalues), ("#2a78d6", heights.fittedvalues)], "heights.svg")

# What if every person has a slope of their own, too?
slopes = mixed("Reaction ~ Days", sleep, "Subject", "1 + Days")
print(slopes.summary())
panels([("black", overall.fittedvalues), ("#2a78d6", heights.fittedvalues), ("#d03b3b", slopes.fittedvalues)], "slopes.svg")
fig, ax, file = together(slopes.fittedvalues, "#d03b3b", "together.svg")
ax.plot(sleep["Days"][:10], overall.fittedvalues[:10], "k", linewidth=2)
save(fig, file)

# And slopes without heights?
only = mixed("Reaction ~ Days", sleep, "Subject", "0 + Days")
print(only.summary())
fig, ax, file = together(only.fittedvalues, "#4a3aa7", "only.svg")
save(fig, file)

# What is shrinkage?
persons = []
for name, own in sleep.groupby("Subject"):
    alone, mine = smf.ols("Reaction ~ Days", own).fit().params, slopes.random_effects[name].values + slopes.fe_params.values
    persons.append({"person": name, "own_height": alone.iloc[0], "own_slope": alone.iloc[1], "height": mine[0], "slope": mine[1]})
persons = pd.DataFrame(persons)
print(persons)
fig, ax = figure()
for _, p in persons.iterrows():
    ax.plot([p["own_slope"], p["slope"]], [p["own_height"], p["height"]], color="#888888", linewidth=1)
ax.plot(persons["own_slope"], persons["own_height"], "o", color="#1baf7a")
ax.plot(persons["slope"], persons["height"], "o", color="#d03b3b")
ax.set(xlabel="slope", ylabel="height on day 0")
save(fig, "shrinkage.svg")
fits = {"heights": (heights, ["Subject"]), "both": (slopes, ["Subject", "Subject/Days"]), "slopes only": (only, ["Subject/Days"])}
pd.concat([fixed_of(n, m) for n, (m, _) in fits.items()]).to_csv("fixed.csv", index=False)
pd.concat([spread_of(n, m, names) for n, (m, names) in fits.items()]).to_csv("spread.csv", index=False)
pd.DataFrame([fit_row(n, m) for n, (m, _) in fits.items()]).to_csv("fits.csv", index=False)
persons.to_csv("persons.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
