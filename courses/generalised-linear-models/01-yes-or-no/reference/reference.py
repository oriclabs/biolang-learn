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
from statsmodels.nonparametric.smoothers_lowess import lowess

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def boxes(rows, x, y, file):
    fig, ax = figure()
    names = sorted(rows[x].unique())
    ax.boxplot([rows.loc[rows[x] == n, y] for n in names], tick_labels=names)
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


def qq_on(ax, values):
    """The sorted values against those of a normal curve, with a line through the quartiles, as R draws it."""
    v = np.sort(values)
    n = len(v)
    a = 3 / 8 if n <= 10 else 1 / 2
    x = stats.norm.ppf((np.arange(1, n + 1) - a) / (n + 1 - 2 * a))
    low, high = np.quantile(v, [0.25, 0.75])
    z = stats.norm.ppf(0.75)
    ax.scatter(x, v, color="black", s=14)
    ax.axline((-z, low), slope=(high - low) / (2 * z), color="blue")
    ax.set(xlabel="theoretical quantiles", ylabel="sample quantiles")


def diagnose(model, smooth, file):
    """The four pictures that tell whether a model may be trusted, as ggResidpanel's resid_panel() arranges them."""
    of = model.get_influence()
    fitted, residual, root = model.fittedvalues, model.resid, np.sqrt(np.abs(of.resid_studentized_internal))
    fig, ((a, b), (c, d)) = figure(6.4, 5.2, nrows=2, ncols=2)
    a.scatter(fitted, residual, color="black", s=14)
    a.axhline(0, color="blue")
    a.set(title="Residual plot", xlabel="predicted values", ylabel="residuals")
    qq_on(b, residual)
    b.set_title("Q-Q plot")
    c.scatter(fitted, root, color="black", s=14)
    c.set(title="Location-scale plot", xlabel="predicted values", ylabel="root of |standardized residuals|")
    if smooth:
        for ax, y in ((a, residual), (c, root)):
            ax.plot(*lowess(y, fitted).T, color="red")
    n = np.arange(1, len(fitted) + 1)
    d.vlines(n, 0, of.cooks_distance[0], color="black", linewidth=1)
    d.scatter(n, of.cooks_distance[0], color="black", s=14)
    d.set(title="Cook's distance", xlabel="observation", ylabel="Cook's distance")
    save(fig, file)


def of_model(what, m):
    """The coefficients of a model as rows, under the names that R gives them."""
    def named(n):
        parts = n.replace("Intercept", "(Intercept)").split(":")
        return ":".join(re.sub(r"\[T\.(.+)\]", r"\1", p) for p in parts)
    return pd.DataFrame({"term": [f"{what}: {named(n)}" for n in m.params.index], "estimate": m.params.to_numpy(), "error": m.bse.to_numpy(), "z": m.tvalues.to_numpy(), "p": m.pvalues.to_numpy()})


def whole(what, m):
    """The numbers that describe a model as a whole."""
    return pd.DataFrame([{"model": what, "deviance": m.deviance, "df": m.df_resid, "null_deviance": m.null_deviance, "aic": m.aic}])


def logistic(formula, rows):
    return smf.glm(formula, rows, family=sm.families.Binomial()).fit()


# Which finches have a pointed beak?
finches = pd.read_csv("data/finches_early.csv")
finches["beak"] = finches["pointed_beak"].map({1: "pointed", 0: "blunt"})
boxes(finches, "beak", "blength", "beak_box.svg")


def points(rows, x, y, file, line=None, xlabel=None, ylabel=None, **style):
    fig, ax = figure()
    ax.scatter(rows[x], rows[y], color="black", s=14)
    if line is not None:
        ax.plot(*line, color="blue", **style)
    ax.set(xlabel=xlabel or x, ylabel=ylabel or y)
    save(fig, file)


points(finches, "blength", "pointed_beak", "beak_points.svg", xlabel="beak length (mm)")

# Why not a straight line?
line = smf.ols("pointed_beak ~ blength", finches).fit()
ends = pd.DataFrame({"blength": [finches["blength"].min(), finches["blength"].max()]})
points(finches, "blength", "pointed_beak", "beak_line.svg", (ends["blength"], line.predict(ends)), xlabel="beak length (mm)")
diagnose(line, True, "beak_diagnostics.svg")

# How does the logistic model do it?
beaks = logistic("pointed_beak ~ blength", finches)
print(beaks.summary())

# What do the coefficients say?
print(beaks.predict(pd.DataFrame({"blength": [15, 10]})), np.exp(beaks.params))
order = finches.assign(fitted=beaks.fittedvalues).sort_values("blength")
points(finches, "blength", "pointed_beak", "beak_curve.svg", (order["blength"], order["fitted"]), xlabel="beak length (mm)", ylabel="probability", linestyle="--", marker="o", markersize=4, alpha=0.5)

# Does one bird decide it all?
cook = beaks.get_influence().cooks_distance[0]
fig, ax = figure()
n = np.arange(1, len(cook) + 1)
ax.vlines(n, 0, cook, color="black", linewidth=1)
ax.scatter(n, cook, color="black", s=14)
ax.set(xlabel="observation", ylabel="Cook's distance")
save(fig, "beak_cook.svg")

# Who has diabetes?
people = pd.read_csv("data/diabetes.csv")
people["result"] = people["test_result"].map({1: "positive", 0: "negative"})
boxes(people, "result", "glucose", "diabetes_box.svg")
points(people, "glucose", "test_result", "diabetes_points.svg")
sugar = logistic("test_result ~ glucose", people)
print(sugar.predict(pd.DataFrame({"glucose": [150]})))

# Where do aphids sit?
roses = pd.read_csv("data/aphids.csv")
rng = np.random.default_rng(1)
fig, ax = figure()
for color, (name, own) in zip(("#1B9E77", "#D95F02"), roses.groupby("cultivar")):
    ax.scatter(own["aphids_present"] + rng.uniform(-0.3, 0.3, len(own)), own["buds"] + rng.uniform(-0.2, 0.2, len(own)), color=color, s=14, label=name)
ax.set_xticks([0, 1], ["absent", "present"])
ax.set(xlabel="aphids", ylabel="buds")
ax.legend(title="cultivar")
save(fig, "aphids.svg")
both = logistic("aphids_present ~ buds + cultivar", roses)
crossed = logistic("aphids_present ~ buds * cultivar", roses)
print(both.predict(pd.DataFrame({"buds": [8, 8], "cultivar": ["harmonie", "mozart"]})))
fits = {"beaks": beaks, "diabetes": sugar, "aphids": both, "aphids, crossed": crossed}
pd.concat(of_model(k, m) for k, m in fits.items()).to_csv("coefficients.csv", index=False)
pd.concat(whole(k, m) for k, m in fits.items()).to_csv("models.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
