"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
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


def compare(what, larger, smaller):
    """Two models, one inside the other: does the larger one lower the deviance by more than chance?"""
    chi2, df = smaller.deviance - larger.deviance, smaller.df_resid - larger.df_resid
    return {"test": what, "chi2": chi2, "df": df, "p": stats.chi2.sf(chi2, df)}


def logistic(formula, rows):
    return smf.glm(formula, rows, family=sm.families.Binomial()).fit()


def deviances(what, outcome, terms, rows, fit):
    """How much each term lowers the deviance after the ones before it, as R's anova()."""
    before = fit(f"{outcome} ~ 1", rows)
    table = [{"term": f"{what}: Null", "df_residual": before.df_resid, "residual_deviance": before.deviance}]
    for k, term in enumerate(terms, 1):
        now = fit(f"{outcome} ~ {' + '.join(terms[:k])}", rows)
        test = compare(term, now, before)
        table.append({"term": f"{what}: {term}", "df": test["df"], "deviance": test["chi2"], "df_residual": now.df_resid, "residual_deviance": now.deviance, "p_value": test["p"]})
        before = now
    return pd.DataFrame(table)[["term", "df", "deviance", "df_residual", "residual_deviance", "p_value"]]


def curve(rows, file, at=None):
    steps = pd.DataFrame({"temp": np.arange(25, 86)})
    fig, ax = figure()
    ax.scatter(rows["temp"], rows["share"], color="black", s=14)
    ax.plot(steps["temp"], logistic("damage + intact ~ temp", rows).predict(steps), color="blue")
    if at:
        ax.axvline(at, color="black", linestyle="--")
    ax.set(xlabel="temperature (F)", ylabel="share of damaged seals")
    save(fig, file)


# What is a deviance?
people = pd.read_csv("data/diabetes.csv")
full = logistic("test_result ~ glucose * diastolic", people)
print(full.summary())

# Is the model better than none?
tests = [compare("diabetes: against no predictor", full, logistic("test_result ~ 1", people))]

# Which term does it need?
tests.append(compare("diabetes: the interaction", full, logistic("test_result ~ glucose + diastolic", people)))
one_by_one = deviances("diabetes", "test_result", ["glucose", "diastolic", "glucose:diastolic"], people, logistic)
print(one_by_one)

# Did the temperature matter for the seals?
flights = pd.read_csv("data/challenger.csv")
flights["intact"] = 6 - flights["damage"]
flights["share"] = flights["damage"] / 6
curve(flights, "seals.svg")
tests.append(compare("seals: temperature", logistic("damage + intact ~ temp", flights), logistic("damage + intact ~ 1", flights)))

# And without the flight at 53 degrees?
warm = flights[flights["temp"] != 53]
curve(warm, "seals_warm.svg", 53)
tests.append(compare("seals without 53 F: temperature", logistic("damage + intact ~ temp", warm), logistic("damage + intact ~ 1", warm)))

# What do the rats' levers depend on?
rats = pd.read_csv("data/levers.csv")
rats["wrong"] = rats["trials"] - rats["correct_presses"]
press = logistic("correct_presses + wrong ~ stress_type * sex + rat_age", rats)
for what, rest in (("against no predictor", "1"), ("age", "stress_type * sex"), ("stress and sex together", "stress_type + sex + rat_age")):
    tests.append(compare(f"levers: {what}", press, logistic(f"correct_presses + wrong ~ {rest}", rats)))
steps = deviances("levers", "correct_presses + wrong", ["stress_type", "sex", "rat_age", "stress_type:sex"], rats, logistic)
pd.DataFrame(tests).to_csv("tests.csv", index=False)
pd.concat([one_by_one, steps]).to_csv("deviance.csv", index=False)
print(pd.DataFrame(tests))

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
