"""The lesson in pandas, scipy and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def draw(plot, file, xlabel="", ylabel="", width=4.8):
    fig, ax = plt.subplots(figsize=(width, 3.4), layout="constrained")
    plot(ax)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    fig.savefig(file)
    plt.close(fig)


def qq(values, file):
    """The sorted values against those of a normal curve, with a line through the quartiles, as R draws it."""
    v = np.sort(values)
    n = len(v)
    a = 3 / 8 if n <= 10 else 1 / 2
    x = stats.norm.ppf((np.arange(1, n + 1) - a) / (n + 1 - 2 * a))
    low, high = np.quantile(v, [0.25, 0.75])
    z = stats.norm.ppf(0.75)
    slope = (high - low) / (2 * z)

    def plot(ax):
        ax.scatter(x, v, color="black", s=14)
        ax.axline((-z, low), slope=slope, color="blue")

    draw(plot, file, "theoretical quantiles", "sample quantiles")


def hist(values, bins, file, label, line=None):
    def plot(ax):
        ax.hist(values, bins=bins, edgecolor="white")
        if line is not None:
            ax.axvline(line, color="red")

    draw(plot, file, label, "count")


def box(values, label, file, name=""):
    draw(lambda ax: ax.boxplot(values, tick_labels=[name]), file, ylabel=label, width=3)


# Read and summarise the fish.
fish = pd.read_csv("data/CS1-onesample.csv")
drug = pd.read_csv("data/CS1-gastric_juices.csv", encoding="utf-8-sig")
lengths, seconds = fish["length"], drug["dissolving_time"]


def describe(what, v):
    q = v.quantile([0, 0.25, 0.5, 0.75, 1]).tolist()
    return {"what": what, "n": len(v), "mean": v.mean(), "sd": v.std(), "min": q[0], "q1": q[1], "median": q[2], "q3": q[3], "max": q[4]}


summaries = pd.DataFrame([describe("guppies (mm)", lengths), describe("drug (s)", seconds)])
summaries.to_csv("summary.csv", index=False)
print(summaries)
box(lengths, "length", "fish_box.svg", "Guanapo")

# Are the data normal enough?
hist(lengths, 15, "fish_hist.svg", "length")
qq(lengths, "fish_qq.svg")
normal_fish = stats.shapiro(lengths)
print(normal_fish)


# What do other shapes look like?
# 200 values of each shape, from a small generator that gives the same ones in every language.
def shares(seed):
    state, out = seed, []
    for _ in range(200):
        state = state * 16807 % 2147483647
        out.append(state / 2147483647)
    return np.array(out)


shapes = {
    "normal": stats.norm.ppf(shares(1984)),
    "uniform": 2 * shares(1985) - 1,
    "t": stats.t.ppf(shares(1986), 5),
    "exponential": -np.log(1 - shares(1987)),
}
looks = []
for name, v in shapes.items():
    hist(v, 20, f"{name}_hist.svg", "sampled value")
    qq(v, f"{name}_qq.svg")
    test = stats.shapiro(v)
    looks.append({"shape": name, "mean": v.mean(), "sd": v.std(ddof=1), "W": test.statistic, "p": test.pvalue})
looks = pd.DataFrame(looks)
looks.to_csv("shapes.csv", index=False)
print(looks)


# Is the mean 20 mm?
def claim(ax):
    x = np.linspace(5, 35, 201)
    ax.fill_between(x, stats.norm.pdf(x, 20, 5), color="#BFBFBF")
    ax.axvline(20, color="#c44101")
    ax.scatter(lengths, np.zeros(len(lengths)), color="black", s=14, zorder=3)


draw(claim, "claim.svg", "length (mm)", "probability density")
t_fish = stats.ttest_1samp(lengths, 20)
print(t_fish, t_fish.confidence_interval())

# What if the data are not normal?
hist(lengths, 10, "fish_median.svg", "length", lengths.median())
box(lengths, "length", "fish_symmetry.svg")


def signed_rank(d, **options):
    """scipy tells the smaller sum of ranks and R the positive one: here it is R's."""
    d = np.round(d, 10)
    ranks = stats.rankdata(np.abs(d))
    return ranks[d > 0].sum(), stats.wilcoxon(d, **options).pvalue


v_fish = signed_rank(lengths - 20, correction=True, method="asymptotic")
print(v_fish)

# Does the drug need 45 seconds?
hist(seconds, 4, "drug_hist.svg", "dissolving_time")
box(seconds, "dissolving_time", "drug_box.svg")
qq(seconds, "drug_qq.svg")
tests = pd.DataFrame([
    ("guppies: Shapiro-Wilk", *normal_fish),
    ("guppies: t-test against 20", t_fish.statistic, t_fish.pvalue),
    ("guppies: Wilcoxon against 20", *v_fish),
    ("drug: Shapiro-Wilk", *stats.shapiro(seconds)),
    ("drug: t-test against 45", *stats.ttest_1samp(seconds, 45)),
    ("drug: Wilcoxon against 45", *signed_rank(seconds - 45, method="exact")),
], columns=["test", "statistic", "p"])
tests.to_csv("tests.csv", index=False)
print(tests)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
