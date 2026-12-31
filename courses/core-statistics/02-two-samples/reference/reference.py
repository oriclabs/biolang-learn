"""The lesson in pandas, scipy and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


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
    ax.set_xlabel("theoretical quantiles")


def boxes(groups, names, label, file, width=4.8):
    fig, ax = plt.subplots(figsize=(width, 3.4), layout="constrained")
    ax.boxplot(groups, tick_labels=names)
    ax.set_ylabel(label)
    fig.savefig(file)
    plt.close(fig)


def describe(what, v):
    return {"what": what, "n": len(v), "mean": np.mean(v), "sd": np.std(v, ddof=1), "min": min(v), "median": np.median(v), "max": max(v)}


def qq(groups, names, file):
    fig, axes = plt.subplots(1, 2, figsize=(6, 3.4), layout="constrained", sharey=True)
    for ax, v, name in zip(axes, groups, names):
        qq_on(ax, v)
        ax.set_title(name)
    axes[0].set_ylabel("sample quantiles")
    fig.savefig(file)
    plt.close(fig)


# How long are the fish in the two rivers?
rivers = pd.read_csv("data/CS1-twosample.csv")
turtles = pd.read_csv("data/CS1-turtle.csv")
aripo, guanapo = (rivers.loc[rivers["river"] == r, "length"] for r in ("Aripo", "Guanapo"))
females, males = (turtles.loc[turtles["sex"] == s, "serum"] for s in ("Female", "Male"))
summaries = pd.DataFrame([describe("Aripo (mm)", aripo), describe("Guanapo (mm)", guanapo), describe("female turtles", females), describe("male turtles", males)])
summaries.to_csv("summary.csv", index=False)
print(summaries)
boxes([aripo, guanapo], ["Aripo", "Guanapo"], "length", "rivers_box.svg")

# Is each group normal?
qq([aripo, guanapo], ["Aripo", "Guanapo"], "rivers_qq.svg")

# Do the two groups spread equally?
print(stats.bartlett(aripo, guanapo), stats.levene(aripo, guanapo))

# Do the means differ?
student = stats.ttest_ind(aripo, guanapo)
print(student, student.confidence_interval())

# And without a normal shape?
print(stats.mannwhitneyu(aripo, guanapo))

# Do male and female turtles differ?
boxes([females, males], ["Female", "Male"], "serum", "turtles_box.svg")
qq([females, males], ["Female", "Male"], "turtles_qq.svg")
rows = []
for what, a, b, names in (("rivers", aripo, guanapo, ("Aripo", "Guanapo")), ("turtles", females, males, ("female", "male"))):
    rows += [(f"{what}: Shapiro-Wilk, {n}", *stats.shapiro(v)) for v, n in ((a, names[0]), (b, names[1]))]
    rows += [(f"{what}: Bartlett", *stats.bartlett(a, b)), (f"{what}: Levene", *stats.levene(a, b)), (f"{what}: Student's t-test", *stats.ttest_ind(a, b))]
    if what == "rivers":
        rows += [("rivers: Welch's t-test", *stats.ttest_ind(a, b, equal_var=False))]
    rows += [(f"{what}: Mann-Whitney", *stats.mannwhitneyu(a, b))]
tests = pd.DataFrame(rows, columns=["test", "statistic", "p"])
tests.to_csv("tests.csv", index=False)
print(tests)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
