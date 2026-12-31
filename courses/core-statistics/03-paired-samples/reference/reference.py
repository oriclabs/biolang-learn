"""The lesson in pandas, scipy and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import itertools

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


def qq(values, file):
    fig, ax = plt.subplots(figsize=(4.8, 3.4), layout="constrained")
    qq_on(ax, values)
    ax.set_ylabel("sample quantiles")
    fig.savefig(file)
    plt.close(fig)


def lines(first, second, names, label, file):
    fig, ax = plt.subplots(figsize=(4.8, 3.4), layout="constrained")
    ax.plot(names, [first, second], color="black", marker="o", markersize=4, linewidth=0.8)
    ax.set_ylabel(label)
    ax.margins(x=0.3)
    fig.savefig(file)
    plt.close(fig)


def signed_rank(d, **options):
    """scipy tells the smaller sum of ranks and R the positive one: here it is R's."""
    d = np.round(d, 10)
    ranks = stats.rankdata(np.abs(d))
    return ranks[d > 0].sum(), stats.wilcoxon(d, **options).pvalue


# How does cortisol change over the day?
cortisol = pd.read_csv("data/CS1-twopaired.csv").pivot(index="patient_id", columns="time", values="cortisol")
morning, evening = cortisol["morning"].to_numpy(), cortisol["evening"].to_numpy()
rng = np.random.default_rng(1)
fig, ax = plt.subplots(figsize=(4.8, 3.4), layout="constrained")
ax.boxplot([evening, morning], tick_labels=["evening", "morning"], showfliers=False)
for k, v in enumerate([evening, morning], 1):
    ax.scatter(k + rng.uniform(-0.05, 0.05, len(v)), v, color="black", s=10, zorder=3)
ax.set_ylabel("Cortisol level (nmol/l)")
fig.savefig("cortisol_box.svg")
plt.close(fig)

# What changes in each woman?
change = evening - morning
boxes(change, [""], "Change in cortisol (nmol/l)", "change_box.svg", 3)
lines(evening, morning, ["evening", "morning"], "cortisol", "pairs.svg")

# Does the mean change?
paired = stats.ttest_rel(evening, morning)
print(paired, paired.confidence_interval())

# May the test be used here?
qq(change, "change_qq.svg")
print(stats.shapiro(change))

# What do the ranks say?
ranks = signed_rank(change, method="exact")
print(ranks)

# Are the front and hind legs of deer equally long?
deer = pd.read_csv("data/CS1-deer.csv").pivot(index="id", columns="leg", values="length")
hind, fore = deer["hindleg"].to_numpy(), deer["foreleg"].to_numpy()
extra = hind - fore
boxes([fore, hind], ["foreleg", "hindleg"], "length", "deer_box.svg")
boxes(extra, [""], "leg_diff", "deer_change.svg", 3)
lines(fore, hind, ["foreleg", "hindleg"], "length", "deer_pairs.svg")
qq(extra, "deer_qq.svg")
# If the legs did not differ, each difference could as well have the other sign: 2^10 ways, all of them tried.
as_far = sum(abs(np.dot(signs, extra)) >= abs(extra.sum()) for signs in itertools.product([1, -1], repeat=10))
summaries = pd.DataFrame([describe("cortisol, morning", morning), describe("cortisol, evening", evening), describe("its change", change),
                          describe("hind leg (cm)", hind), describe("foreleg (cm)", fore), describe("their difference", extra)])
summaries.to_csv("summary.csv", index=False)
print(summaries)
tests = pd.DataFrame([
    ("cortisol: paired t-test", *paired),
    ("cortisol: Welch's t-test, pairs ignored", *stats.ttest_ind(evening, morning, equal_var=False)),
    ("cortisol: Shapiro-Wilk of the changes", *stats.shapiro(change)),
    ("cortisol: Wilcoxon signed rank", *ranks),
    ("deer: Shapiro-Wilk of the differences", *stats.shapiro(extra)),
    ("deer: Wilcoxon signed rank", *signed_rank(extra, correction=True, method="asymptotic")),
    ("deer: paired t-test", *stats.ttest_rel(hind, fore)),
    ("deer: permutation test", extra.mean(), as_far / 1024),
], columns=["test", "statistic", "p"])
tests.to_csv("tests.csv", index=False)
print(tests)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
