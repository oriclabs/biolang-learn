"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import re

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import optimize, stats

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


DARK = ["#1B9E77", "#D95F02", "#7570B3"]


def poisson(formula, rows):
    return smf.glm(formula, rows, family=sm.families.Poisson()).fit()


def with_alpha(formula, rows, alpha):
    return smf.glm(formula, rows, family=sm.families.NegativeBinomial(alpha=alpha)).fit()


def negative(formula, rows):
    """A negative binomial model at the most likely alpha, which is R's 1 / theta."""
    best = optimize.minimize_scalar(lambda a: -with_alpha(formula, rows, np.exp(a)).llf, bounds=(-8, 4), method="bounded", options={"xatol": 1e-9})
    m = with_alpha(formula, rows, np.exp(best.x))
    m.theta = np.exp(-best.x)
    return m


def curves(rows, x, y, group, m, low, high, file, **labels):
    fig, ax = figure()
    for color, (name, own) in zip(DARK, rows.groupby(group)):
        ax.scatter(own[x], own[y], color=color, s=14, label=name)
        if m is not None:
            at = pd.DataFrame({x: np.linspace(low, high, 101), group: name})
            ax.plot(at[x], m.predict(at), color=color)
    ax.legend(title=group)
    ax.set(**labels)
    save(fig, file)


# How many parasites does a fish have?
fish = pd.read_csv("data/parasites.csv")
names = {"xlabel": "length of the fish (cm)", "ylabel": "parasites"}
curves(fish, "fish_length", "parasite_count", "lake", None, 10, 40, "parasites.svg", **names)
rng = np.random.default_rng(1)
fig, ax = figure()
lakes = [own["parasite_count"] for _, own in fish.groupby("lake")]
ax.violinplot(lakes, positions=[0, 1, 2], showextrema=False, widths=0.9)
for i, own in enumerate(lakes):
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(own)), own, color="black", s=14)
ax.set_xticks([0, 1, 2], ["A", "B", "C"])
ax.set(xlabel="lake", ylabel="parasites")
save(fig, "parasites_lakes.svg")

# Does a Poisson model do?
crossed = "parasite_count ~ lake * fish_length"
plain = poisson(crossed, fish)
print(plain.pearson_chi2 / plain.df_resid)

# What does the negative binomial model change?
wide = negative(crossed, fish)
print(wide.summary(), wide.theta)
curves(fish, "fish_length", "parasite_count", "lake", plain, 10, 40, "parasites_poisson.svg", title="Poisson", **names)
curves(fish, "fish_length", "parasite_count", "lake", wide, 10, 40, "parasites_negative.svg", title="negative binomial", **names)

# Which terms does it need?
added = negative("parasite_count ~ lake + fish_length", fish)
gain = 2 * (wide.llf - added.llf)
print(gain, stats.chi2.sf(gain, 2))
terms = ["1", "lake", "fish_length", "lake:fish_length"]
steps, before = [], None
for k, term in enumerate(terms, 1):
    m = with_alpha(f"parasite_count ~ {' + '.join(terms[:k])}", fish, 1 / wide.theta)
    row = {"term": "Null" if before is None else term, "df_residual": m.df_resid, "residual_deviance": m.deviance}
    if before is not None:
        row.update(df=before.df_resid - m.df_resid, deviance=before.deviance - m.deviance)
        row["p_value"] = stats.chi2.sf(row["deviance"], row["df"])
    steps.append(row)
    before = m
steps = pd.DataFrame(steps)[["term", "df", "deviance", "df_residual", "residual_deviance", "p_value"]]
print(steps)

# Does the treatment stop the bacteria?
dishes = pd.read_csv("data/bacteria.csv")
colonies = negative("colony_count ~ treatment + incubation_time", dishes)
curves(dishes, "incubation_time", "colony_count", "treatment", colonies, 12, 24, "bacteria.svg", xlabel="hours", ylabel="colonies")
better = 2 * (colonies.llf - negative("colony_count ~ 1", dishes).llf)
print(better, stats.chi2.sf(better, 3))

# Why does no model fit the Galapagos plants?
plants = pd.read_csv("data/galapagos.csv")
some = plants[plants["endemics"] > 0].copy()
some["log_endemics"] = np.log(some["endemics"])
some["log_species"] = np.log(some["species"])
e = pd.DataFrame({"endemics": np.linspace(0, 95, 101)})
at = pd.DataFrame({"log_endemics": np.linspace(0, np.log(95), 101)})
power = negative("species ~ log_endemics", some)
panels = [("Poisson", plants, "endemics", "species", poisson("species ~ endemics", plants), e), ("negative binomial", plants, "endemics", "species", negative("species ~ endemics", plants), e),
          ("line through the logarithms", some, "log_endemics", "log_species", smf.ols("log_species ~ log_endemics", some).fit(), at), ("negative binomial of the log", some, "log_endemics", "species", power, at)]
fig, axes = figure(7, 5.6, nrows=2, ncols=2)
for ax, letter, (title, rows, x, y, m, where) in zip(axes.flat, "ABCD", panels):
    ax.scatter(rows[x], rows[y], color="black", s=14)
    ax.plot(where[x], m.predict(where), color="blue")
    ax.set(title=f"{letter}  {title}", xlabel=x, ylabel=y)
save(fig, "galapagos.svg")
print(negative("species ~ endemics", some).aic + 2, power.aic + 2)


def whole_nb(what, m):
    """R counts theta as one more estimate in the AIC."""
    return {"model": what, "theta": m.theta, "deviance": m.deviance, "df": m.df_resid, "null_deviance": m.null_deviance, "aic": m.aic + 2}


fits = {"fish": wide, "fish, additive": added, "bacteria": colonies, "plants, logarithm": power}
pd.concat(of_model(k, m) for k, m in {"fish, Poisson": plain, **fits}.items()).to_csv("coefficients.csv", index=False)
pd.DataFrame([whole_nb(k, m) for k, m in fits.items()]).to_csv("models.csv", index=False)
steps.to_csv("deviance.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
