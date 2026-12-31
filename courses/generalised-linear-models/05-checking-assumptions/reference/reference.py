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


def logistic(formula, rows):
    return smf.glm(formula, rows, family=sm.families.Binomial()).fit()


def cook(m, file):
    d = m.get_influence().cooks_distance[0]
    n = np.arange(1, len(d) + 1)
    fig, ax = figure()
    ax.vlines(n, 0, d, color="black", linewidth=1)
    ax.scatter(n, d, color="black", s=14)
    ax.set(xlabel="observation", ylabel="Cook's distance")
    save(fig, file)
    return d


# What must hold for a generalised linear model?
people = pd.read_csv("data/diabetes.csv")
print(people["test_result"].value_counts())

# Does anybody pull the model over?
full = logistic("test_result ~ glucose * diastolic", people)
far = cook(full, "diabetes_cook.svg")


# Do the predictors say the same thing?
def inflation(what, m):
    """Variance inflation from the correlations of the coefficients: for terms of several coefficients as a whole."""
    r = m.cov_params().to_numpy()[1:, 1:]
    r = r / np.sqrt(np.outer(np.diag(r), np.diag(r)))
    info = m.model.data.design_info
    slices = {n: slice(s.start - 1, s.stop - 1) for n, s in info.term_name_slices.items() if n != "Intercept"}
    det = np.linalg.det
    rest = lambda s: np.delete(np.delete(r, s, 0), s, 1)
    return pd.DataFrame([{"term": f"{what}: {n}", "vif": det(r[s, s]) * det(rest(s)) / det(r)} for n, s in slices.items()])


crossed = inflation("diabetes, crossed", full)
added = inflation("diabetes", logistic("test_result ~ glucose + diastolic", people))
print(crossed, added)

# Are the rats' levers sound?
rats = pd.read_csv("data/levers.csv")
rats["wrong"] = rats["trials"] - rats["correct_presses"]
press = logistic("correct_presses + wrong ~ stress_type * sex + rat_age", rats)
rats_far = cook(press, "levers_cook.svg")
levers = inflation("levers", press)

# Can the seeds be modelled?
seeds = pd.read_csv("data/seeds.csv")
seeds["house"] = "g" + seeds["greenhouse"].astype(str)
fig, axes = figure(7, 5, nrows=2, ncols=2, sharey=True, sharex=True)
levels = ["low", "medium", "high"]
for ax, (house, own) in zip(axes.flat, seeds.groupby("greenhouse")):
    for color, (light, some) in zip(("#1B9E77", "#D95F02"), own.groupby("light_condition")):
        ax.scatter(some["watering_freq"].map(levels.index), some["germinated"] / some["total_seeds"], color=color, s=14, label=light)
    ax.set_xticks(range(3), levels)
    ax.set_title(f"greenhouse {house}")
axes[0, 0].legend()
fig.supxlabel("watering")
fig.supylabel("share of seeds that germinated")
save(fig, "seeds.svg")
sowings = []
for terms in ("light_condition * watering_freq", "light_condition * watering_freq + house"):
    sown = logistic(f"germinated + not_germinated ~ {terms}", seeds)
    sowings.append({"model": terms.replace(" ", ""), "deviance": sown.deviance, "df": sown.df_resid, "aic": sown.aic, "pearson": sown.pearson_chi2, "scatter": sown.pearson_chi2 / sown.df_resid, "fit_p": stats.chi2.sf(sown.deviance, sown.df_resid)})
seeds_far = cook(sown, "seeds_cook.svg")
largest = {"diabetes": far, "levers": rats_far, "seeds": seeds_far}
pd.DataFrame([{"model": k, "largest": d.max(), "row": int(d.argmax()) + 1} for k, d in largest.items()]).to_csv("influence.csv", index=False)
pd.concat([crossed, added, levers, inflation("seeds", sown)]).to_csv("inflation.csv", index=False)
pd.DataFrame(sowings).to_csv("seeds_models.csv", index=False)
print(pd.DataFrame(sowings))

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
