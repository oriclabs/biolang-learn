"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import re

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def of_model(what, m):
    """The coefficients of a model as rows, under the names that R gives them."""
    def named(n):
        n = re.sub(r"C\((\w+), .*?\)\)", r"\1", n)
        parts = n.replace("Intercept", "(Intercept)").split(":")
        return ":".join(re.sub(r"\[T\.(.+)\]", r"\1", p) for p in parts)
    return pd.DataFrame({"term": [f"{what}: {named(n)}" for n in m.params.index], "estimate": m.params.to_numpy(), "error": m.bse.to_numpy(), "z": m.tvalues.to_numpy(), "p": m.pvalues.to_numpy()})


def whole(what, m):
    """The numbers that describe a model as a whole."""
    return pd.DataFrame([{"model": what, "deviance": m.deviance, "df": m.df_resid, "null_deviance": m.null_deviance, "aic": m.aic}])


DARK = ["#1B9E77", "#D95F02", "#7570B3", "#E7298A"]


def logistic(formula, rows):
    """The outcome is written as successes + failures."""
    return smf.glm(formula, rows, family=sm.families.Binomial()).fit()


def coloured(ax, rows, x, y, by, title=None):
    for color, (name, own) in zip(DARK, rows.groupby(by)):
        ax.scatter(own[x], own[y], color=color, s=14, label=name)
    ax.legend(title=title or by)


# When did the seals of the shuttle fail?
flights = pd.read_csv("data/challenger.csv")
flights["intact"] = 6 - flights["damage"]
flights["share"] = flights["damage"] / 6
fig, ax = figure()
ax.scatter(flights["temp"], flights["share"], color="black", s=14)
ax.set(xlabel="temperature (F)", ylabel="share of damaged seals")
save(fig, "seals.svg")

# How does the model know how many there were?
seals = logistic("damage + intact ~ temp", flights)
print(seals.summary())

# What was to be expected at 31 degrees?
cold = pd.DataFrame({"temp": np.arange(25, 86)})
p = seals.get_prediction(cold)
cold = cold.assign(fit=p.predicted_mean, link=p.linpred.predicted_mean, link_error=p.linpred.se)
fig, ax = figure()
ax.plot(cold["temp"], cold["fit"], color="blue")
ax.scatter(flights["temp"], flights["share"], color="black", s=14)
ax.axvline(31, color="black", linestyle="--")
ax.set(xlabel="temperature (F)", ylabel="share of damaged seals")
save(fig, "seals_curve.svg")
print(cold[cold["temp"] == 31])

# Which rats press the right lever?
rats = pd.read_csv("data/levers.csv")
rats["group"] = rats["sex"] + ", " + rats["stress_type"]
rats["wrong"] = rats["trials"] - rats["correct_presses"]
fig, axes = figure(6.4, 3.4, ncols=2, sharey=True)
for ax, (name, own) in zip(axes, rats.groupby("stress_type")):
    coloured(ax, own, "rat_age", "prop_correct", "sex")
    ax.set(title=name, xlabel="age (weeks)")
axes[0].set_ylabel("share of correct presses")
save(fig, "levers.svg")
press = logistic("correct_presses + wrong ~ stress_type * sex + rat_age", rats)
print(press.summary())
fig, ax = figure(5.6)
coloured(ax, rats, "rat_age", "prop_correct", "group")
ages = np.linspace(9, 15, 100)
for color, name in zip(DARK, sorted(rats["group"].unique())):
    sex, stress = name.split(", ")
    ax.plot(ages, press.predict(pd.DataFrame({"sex": sex, "stress_type": stress, "rat_age": ages})), color=color)
ax.set(xlabel="age (weeks)", ylabel="share of correct presses")
save(fig, "levers_curves.svg")

# What does the growth factor do to stem cells?
plates = pd.read_csv("data/stemcells.csv")
fig, ax = figure(5.6)
coloured(ax, plates, "time_in_culture", "prop_marker_positive", "growth_factor_conc")
ax.set(xlabel="days in culture", ylabel="share of cells with the marker")
save(fig, "stemcells.svg")
plates["without"] = plates["total_cells"] - plates["marker_positive_cells"]
cells = logistic("marker_positive_cells + without ~ C(growth_factor_conc, Treatment('low')) + time_in_culture", plates)
print(cells.summary())
fits = {"seals": seals, "levers": press, "stem cells": cells}
pd.concat(of_model(k, m) for k, m in fits.items()).to_csv("coefficients.csv", index=False)
pd.concat(whole(k, m) for k, m in fits.items()).to_csv("models.csv", index=False)
cold[cold["temp"].isin([31, 53, 70])].to_csv("predicted.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
