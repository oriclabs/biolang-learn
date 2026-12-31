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
from statsmodels.nonparametric.smoothers_lowess import lowess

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


def qq_panel(ax, values, title):
    values = np.sort(values)
    x = stats.norm.ppf((np.arange(1, len(values) + 1) - (0.375 if len(values) <= 10 else 0.5)) / (len(values) + (0.25 if len(values) <= 10 else 0)))
    low, high = np.quantile(values, [0.25, 0.75])
    slope = (high - low) / (stats.norm.ppf(0.75) - stats.norm.ppf(0.25))
    ax.axline((0, (low + high) / 2), slope=slope, color="#2a78d6")
    ax.plot(x, values, "k.")
    ax.set(title=title, xlabel="normal quantiles", ylabel="ours")


def diagnose(fitted, residual, scale, file):
    """The pictures that tell whether a mixed model may be trusted."""
    fitted, residual = np.asarray(fitted), np.asarray(residual)
    scaled = residual / np.sqrt(scale)
    root = np.sqrt(np.abs(scaled))
    fig, (a, b, c) = figure(7.8, 2.8, ncols=3)
    for ax, y, title, label in ((a, residual, "Is a line right?", "residual"), (b, root, "Is the scatter even?", "root of |scaled residual|")):
        ax.plot(fitted, y, "k.")
        ax.plot(*lowess(y, fitted, frac=2 / 3, delta=0.01 * np.ptp(fitted)).T, color="#2a78d6")
        ax.set(title=title, xlabel="fitted", ylabel=label)
    a.axhline(0, linestyle="--", color="black", linewidth=1)
    qq_panel(c, scaled, "Normal residuals?")
    save(fig, file)
    return scaled


def five(what, s):
    return {"model": what, "min": s.min(), "q1": np.quantile(s, 0.25), "median": np.median(s), "q3": np.quantile(s, 0.75), "max": s.max()}


def shape(what, values):
    w, p = stats.shapiro(values)
    return {"what": what, "W": w, "p": p}


# Do the residuals look like noise?
sleep = pd.read_csv("data/sleepstudy.csv")
model = mixed("Reaction ~ Days", sleep, "Subject", "1 + Days")
scaled = diagnose(model.fittedvalues, model.resid, model.scale, "sleep.svg")
print(sleep[np.abs(scaled) > 3])

# Are the people normal, too?
persons = pd.DataFrame(model.random_effects).T
fig, (a, b) = figure(5.6, 2.8, ncols=2)
qq_panel(a, persons.iloc[:, 0].values, "Heights of the persons")
qq_panel(b, persons.iloc[:, 1].values, "Slopes of the persons")
save(fig, "persons.svg")
shapes = [shape("sleep: residuals", scaled), shape("sleep: heights of the persons", persons.iloc[:, 0]), shape("sleep: slopes of the persons", persons.iloc[:, 1])]
print(pd.DataFrame(shapes))

# Could the model have made this data?
rng = np.random.default_rng(3)
fig, ax = figure()
at = np.linspace(100, 550, 200)
for _ in range(30):
    u = rng.multivariate_normal([0, 0], np.asarray(model.cov_re), 18)[np.repeat(range(18), 10)]
    made = model.predict(sleep) + u[:, 0] + u[:, 1] * sleep["Days"] + rng.normal(0, np.sqrt(model.scale), 180)
    ax.plot(at, stats.gaussian_kde(made)(at), color="#9ec5f4", linewidth=1)
ax.plot(at, stats.gaussian_kde(sleep["Reaction"])(at), color="#0b6b3a", linewidth=2)
ax.set(xlabel="Reaction", ylabel="density")
save(fig, "imitations.svg")

# Does one person decide the result?
left_out = []
for person in sleep["Subject"].unique():
    m = mixed("Reaction ~ Days", sleep[sleep["Subject"] != person], "Subject", "1 + Days")
    left_out.append({"person": person, "slope": m.fe_params["Days"], "error": m.bse_fe["Days"], "sd": np.sqrt(m.scale)})
left_out = pd.DataFrame(left_out)
print(left_out)
fig, ax = figure(6.4)
ax.axhline(model.fe_params["Days"], color="#2a78d6")
ax.plot(left_out["person"].astype(str), left_out["slope"], "ko")
ax.tick_params(axis="x", labelsize=8)
ax.set(xlabel="without this person", ylabel="ms a day")
save(fig, "left-out.svg")

# How do the dragons do?
dragons = pd.read_csv("data/dragons.csv")
added = mixed("intelligence ~ wingspan + scales", dragons, "mountain", "1 + wingspan")
of_dragons = diagnose(added.fittedvalues, added.resid, added.scale, "dragons.svg")

# What does a bad fit look like?
# The variance between genotypes comes out as zero, which leaves a model with populations only.
plants = pd.read_csv("data/Arabidopsis.csv").rename(columns={"total.fruits": "fruits"})
crowded = mixed("fruits ~ C(nutrient) + C(rack) + status + amd + reg", plants, "popu")
of_plants = diagnose(crowded.fittedvalues, crowded.resid, crowded.scale, "plants.svg")
shapes += [shape("dragons: residuals", of_dragons), shape("plants: residuals", of_plants)]
heights, slopes = mixed("Reaction ~ Days", sleep, "Subject"), mixed("Reaction ~ Days", sleep, "Subject", "0 + Days")
fives = pd.DataFrame([five("sleep: heights and slopes", scaled), five("sleep: heights", heights.resid / np.sqrt(heights.scale)), five("sleep: slopes", slopes.resid / np.sqrt(slopes.scale)), five("dragons", of_dragons), five("plants", of_plants)])
print(fives)
pd.DataFrame(shapes).to_csv("shapes.csv", index=False)
fives.to_csv("residuals.csv", index=False)
left_out.to_csv("left_out.csv", index=False)
pd.DataFrame({"what": ["plants without fruit", "plants expected to have less than none"], "value": [(plants["fruits"] == 0).sum(), (crowded.fittedvalues < 0).sum()]}).to_csv("summary.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
