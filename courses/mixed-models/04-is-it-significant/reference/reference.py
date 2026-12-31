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


def compare(what, large, small, df):
    """The likelihood ratio test of a model against a smaller one, both fitted by maximum likelihood."""
    chi2 = max(0, 2 * (large.llf - small.llf))
    return {"test": what, "chi2": chi2, "df": df, "p": stats.chi2.sf(chi2, df)}


def fit(formula, rows, groups, slopes):
    return mixed(formula, rows, groups, slopes, reml=False)


# Is the model better than none?
sleep = pd.read_csv("data/sleepstudy.csv")
full = fit("Reaction ~ Days", sleep, "Subject", "1 + Days")
whole = compare("sleep: the whole model", full, smf.ols("Reaction ~ 1", sleep).fit(), 4)
print(whole)

# Is the slope real? A likelihood ratio test
days = compare("sleep: days", full, fit("Reaction ~ 1", sleep, "Subject", "1 + Days"), 1)
print(days)

# What do estimated degrees of freedom say?
print("statsmodels does not estimate degrees of freedom; see the R program")

# May a t be read as a z?
print(2 * stats.norm.sf(6.771), full.pvalues["Days"])

# What does chance alone do? The bootstrap
print("left out here, for the time it takes; see the two other programs")

# Do people differ in their slopes?
slopes = compare("sleep: slopes of the persons", full, fit("Reaction ~ Days", sleep, "Subject", "1"), 2)
print(slopes)

# Which effects do the dragons need?
dragons = pd.read_csv("data/dragons.csv")
both = fit("intelligence ~ wingspan * scales", dragons, "mountain", "1 + wingspan")
added = fit("intelligence ~ wingspan + scales", dragons, "mountain", "1 + wingspan")
tests = pd.DataFrame([
    whole, days, slopes,
    compare("dragons: the whole model", both, smf.ols("intelligence ~ 1", dragons).fit(), 6),
    compare("dragons: interaction", both, added, 1),
    compare("dragons: scales", added, fit("intelligence ~ wingspan", dragons, "mountain", "1 + wingspan"), 1),
    compare("dragons: wingspan", added, fit("intelligence ~ scales", dragons, "mountain", "1 + wingspan"), 1),
    compare("dragons: heights of the ranges", both, fit("intelligence ~ wingspan * scales", dragons, "mountain", "0 + wingspan"), 2),
    compare("dragons: slopes of the ranges", both, fit("intelligence ~ wingspan * scales", dragons, "mountain", "1"), 2),
])
print(tests)
drawn = mixed("intelligence ~ wingspan + scales", dragons, "mountain", "1 + wingspan").fittedvalues
fig, axes = figure(7.6, 2.6, ncols=5, sharex=True, sharey=True)
for ax, (name, own) in zip(axes, dragons.groupby("mountain")):
    for color, (_, kind) in zip(COLORS, own.sort_values("wingspan").groupby("scales")):
        ax.plot(kind["wingspan"], kind["intelligence"], "o", color=color, markersize=2)
        ax.plot(kind["wingspan"], drawn[kind.index], color=color)
    ax.set_title(name, fontsize=9)
fig.supxlabel("wingspan")
fig.supylabel("intelligence")
save(fig, "lines.svg")

# Does the bootstrap agree?
tests.to_csv("tests.csv", index=False)

# Why do some digits differ from the course?
print(f"criterion of the dragon model by maximum likelihood: {-2 * both.llf:.6f}")

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
