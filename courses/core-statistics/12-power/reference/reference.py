"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from scipy.optimize import brentq
from statsmodels.stats.power import TTestIndPower, TTestPower

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def boxes(rows, x, y, file):
    fig, ax = figure()
    rows = rows.dropna(subset=[y])
    names = sorted(rows[x].unique())
    ax.boxplot([rows.loc[rows[x] == n, y] for n in names], tick_labels=names)
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


def f2_needs(u, f2, alpha, power):
    """The residual degrees of freedom that a linear model needs, by the noncentral F distribution, as R's pwr.f2.test()."""
    return brentq(lambda v: stats.ncf.sf(stats.f.isf(alpha, u, v), u, v, f2 * (u + v + 1)) - power, 2, 1e6, xtol=1e-9)


def cohen(change):
    return abs(np.mean(change) / np.std(change, ddof=1))


plans = []


def plan(what, effect, alpha, power, needed):
    plans.append({"plan": what, "effect": effect, "alpha": alpha, "power": power, "needed": needed, "rounded": int(np.ceil(needed))})


# How many people for a medium effect?
two, one = TTestIndPower(), TTestPower()
plan("two groups, d = 0.5", 0.5, 0.05, 0.8, two.solve_power(effect_size=0.5, alpha=0.05, power=0.8))

# Which effect can 30 people in each group show?
plan("two groups of 30, smallest effect", two.solve_power(nobs1=30, alpha=0.05, power=0.8), 0.05, 0.8, 30)

# How does power grow?
curves = pd.DataFrame([{"effect": d, "n": n, "power": two.power(d, n, 0.05)} for d in (0.2, 0.5, 0.8) for n in range(5, 101, 5)])
fig, ax = figure()
for color, (d, own) in zip(("#1B9E77", "#D95F02", "#7570B3"), curves.groupby("effect")):
    ax.plot(own["n"], own["power"], color=color, marker="o", markersize=4, label=d)
ax.axhline(0.8, color="grey")
ax.set(xlabel="people in each group", ylabel="power")
ax.legend(title="effect")
save(fig, "curves.svg")

# How many fish would have been enough?
fish = pd.read_csv("data/CS1-twosample.csv")
boxes(fish, "river", "length", "fish_box.svg")
print(stats.ttest_ind(*(own["length"] for _, own in fish.groupby("river"))))
plan("fish of two rivers, d = 0.94", 0.94, 0.05, 0.8, two.solve_power(effect_size=0.94, alpha=0.05, power=0.8))

# And for three groups or a line?
lobsters = pd.read_csv("data/CS2-lobsters.csv")
boxes(lobsters, "diet", "weight", "lobsters_box.svg")
print(smf.ols("weight ~ diet", lobsters).fit().rsquared)
plan("lobsters on three foods, f2 = 0.219", 0.219, 0.05, 0.8, f2_needs(2, 0.219, 0.05, 0.8))

# One sample, and pairs
caught = cohen(pd.read_csv("data/CS1-onesample.csv")["length"] - 20)
plan("fish against 20 mm", caught, 0.05, 0.8, one.solve_power(effect_size=caught, alpha=0.05, power=0.8))
plan("the same, stricter", caught, 0.01, 0.9, one.solve_power(effect_size=caught, alpha=0.01, power=0.9))
plan("20 pairs, smallest effect", one.solve_power(nobs=20, alpha=0.05, power=0.8), 0.05, 0.8, 20)
cortisol = pd.read_csv("data/CS1-twopaired.csv").pivot(index="patient_id", columns="time", values="cortisol")
fall = cohen(cortisol["evening"] - cortisol["morning"])
plan("cortisol, pairs", fall, 0.01, 0.8, one.solve_power(effect_size=fall, alpha=0.01, power=0.8))

# Mussels, seizures and a new drug
mussels = pd.read_csv("data/CS6-shelllength.csv")
boxes(mussels, "location", "length", "mussels_box.svg")
shell = smf.ols("length ~ location", mussels).fit()
patients = pd.read_csv("data/CS6-epilepsy1.csv")
fig, ax = figure()
ax.scatter(patients["age"], patients["seizure"], color="black", s=14)
ax.set(xlabel="age", ylabel="seizure")
save(fig, "epilepsy.svg")
age = smf.ols("seizure ~ age", patients).fit()
for what, u, m, power in (("mussels from five places", 4, shell, 0.8), ("seizures by age", 1, age, 0.9)):
    f2 = m.rsquared / (1 - m.rsquared)
    plan(what, f2, 0.05, power, f2_needs(u, f2, 0.05, power))
plan("a drug, sex and age, with interactions", 0.15, 0.05, 0.9, f2_needs(6, 0.15, 0.05, 0.9))
pd.DataFrame(plans).to_csv("plans.csv", index=False)
few = curves[curves["n"].isin([20, 50, 100])]
pd.DataFrame({"curve": [f"d = {d}, n = {n}" for d, n in zip(few["effect"], few["n"])], "power": few["power"].to_numpy()}).to_csv("curves.csv", index=False)
print(pd.DataFrame(plans))

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
