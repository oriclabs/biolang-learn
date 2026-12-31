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
        parts = n.replace("Intercept", "(Intercept)").split(":")
        return ":".join(re.sub(r"\[T\.(.+)\]", r"\1", p) for p in parts)
    return pd.DataFrame({"term": [f"{what}: {named(n)}" for n in m.params.index], "estimate": m.params.to_numpy(), "error": m.bse.to_numpy(), "z": m.tvalues.to_numpy(), "p": m.pvalues.to_numpy()})


def whole(what, m):
    """The numbers that describe a model as a whole."""
    return pd.DataFrame([{"model": what, "deviance": m.deviance, "df": m.df_resid, "null_deviance": m.null_deviance, "aic": m.aic}])


def judge(what, m):
    chi2 = m.null_deviance - m.deviance
    return {"model": what, "deviance": m.deviance, "df": m.df_resid, "fit_p": stats.chi2.sf(m.deviance, m.df_resid), "pearson": m.pearson_chi2, "scatter": m.pearson_chi2 / m.df_resid, "chi2": chi2, "p": stats.chi2.sf(chi2, 1)}


def points(rows, x, y, file, line=None):
    fig, ax = figure()
    ax.scatter(rows[x], rows[y], color="black", s=14)
    if line is not None:
        ax.plot(line[x], line[y], color="blue")
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


# Do larger islands have more species?
islands = pd.read_csv("data/islands.csv")
points(islands, "area", "species", "islands.svg")

# How does a model of counts work?
kinds = smf.glm("species ~ area", islands, family=sm.families.Poisson()).fit()
print(kinds.summary())

# What does the curve look like?
grown = pd.DataFrame({"area": np.arange(10, 51)})
grown["species"] = kinds.predict(grown)
points(islands, "area", "species", "islands_curve.svg", grown)

# Is the scatter that of a Poisson distribution?
print(judge("islands", kinds), kinds.get_influence().cooks_distance[0].max())

# Did the seat belt law save lives?
belts = pd.read_csv("data/seatbelts.csv")
rng = np.random.default_rng(1)
fig, ax = figure()
for i, law in enumerate((0, 1)):
    own = belts.loc[belts["law"] == law, "casualties"]
    ax.boxplot(own, positions=[i], widths=0.6)
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(own)), own, color="black", s=14)
ax.set_xticks([0, 1], ["before", "after"])
ax.set(xlabel="the seat belt law", ylabel="casualties")
save(fig, "belts_law.svg")
drop = smf.glm("casualties ~ year", belts, family=sm.families.Poisson()).fit()
trend = pd.DataFrame({"year": np.arange(1969, 1986)})
trend["casualties"] = drop.predict(trend)
points(belts, "year", "casualties", "belts_curve.svg", trend)

# Can you believe that model?
print(judge("belts", drop))
pd.concat([of_model("islands", kinds), of_model("belts", drop)]).to_csv("coefficients.csv", index=False)
pd.DataFrame([judge("islands", kinds), judge("belts", drop)]).to_csv("fit.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
