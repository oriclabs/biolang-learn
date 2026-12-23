"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, median_abs_deviation, norm, rankdata, spearmanr, ttest_ind

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


class RandomR:
    """The random numbers of R's set.seed(seed): the same generator as NumPy's MT19937, begun as R begins it."""

    def __init__(self, seed):
        words = []
        for i in range(50 + 625):
            seed = (69069 * seed + 1) % 2**32
            words.append(seed)
        self.bits = np.random.MT19937()
        self.bits.state = {"bit_generator": "MT19937", "state": {"key": np.array(words[51:], dtype=np.uint32), "pos": 624}}

    def uniform(self, size):
        """R's runif()."""
        return self.bits.random_raw(size) * 2.3283064365386963e-10

    def normal(self, size):
        """R's rnorm(): two random numbers for each, sent through the normal quantiles."""
        u = self.uniform(2 * size)
        return norm.ppf((np.floor(2**27 * u[::2]) + u[1::2]) / 2**27)


def two_panels(file, left, right):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
    left(axes[0])
    right(axes[1])
    fig.savefig(file)


# Make one mistake in a hundred.
clean = RandomR(1).normal(100)
x = clean.copy()
x[22] = 100
fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
ax.boxplot(x, widths=0.3, medianprops={"color": "black"})
ax.set(xticks=[])
fig.savefig("outlier_box.svg")
print(f"The average is {x.mean():.4g} and the SD is {x.std(ddof=1):.4g}")

# Use the median and the MAD.
methods = {"mean": np.mean, "median": np.median, "SD": lambda v: v.std(ddof=1), "MAD": lambda v: 1.4826 * median_abs_deviation(v)}
summaries = pd.DataFrame([(what, f(clean), f(x)) for what, f in methods.items()], columns=["what", "before", "after"])
for s in summaries.itertuples():
    print(f"{s.what}: {s.before:.3f} before the mistake, {s.after:.3f} after it")

# Make two mistakes in one row.
r = RandomR(1)
x, y = r.normal(100), r.normal(100)
x[22], y[22] = 100, 84
others = np.arange(100) != 22
pearson, without = np.corrcoef(x, y)[0, 1], np.corrcoef(x[others], y[others])[0, 1]


def cloud(ax, a, b, correlation, line):
    ax.plot(a, b, "o", color="#1B9E77", markersize=4)
    if line:
        ax.axline((0, 0), slope=1, color="black", linewidth=1)
    ax.set(xlim=(-7, 104), ylim=(-7, 104), title=f"correlation={correlation:.3f}", xlabel="x", ylabel="y")


fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
cloud(ax, x, y, pearson, True)
fig.savefig("outlier_scatter.svg")
print(f"correlation of 100 pairs with one mistake: {pearson:.3f}; without that pair {without:.3f}")

# Replace values by ranks.
spearman = spearmanr(x, y).statistic
two_panels("ranks.svg", lambda ax: cloud(ax, x, y, pearson, False), lambda ax: cloud(ax, rankdata(x), rankdata(y), spearman, True))
print(f"Spearman's correlation: {spearman:.3f}")
correlations = pd.DataFrame([("Pearson", pearson, without), ("Spearman", spearman, spearmanr(x[others], y[others]).statistic)], columns=["what", "with_mistake", "without"])

# Take the log of ratios.
above, under = 2 ** r.normal(100), 2 ** r.normal(100)
ratios = above / under
logs = np.log2(ratios)


def histogram(ax, v, name, step):
    ax.hist(v, bins=np.arange(np.floor(v.min() / step), np.ceil(v.max() / step) + 1) * step, color="lightgrey", edgecolor="black")
    ax.set(title=f"Histogram of {name}", xlabel=name, ylabel="Frequency")


two_panels("log_ratios.svg", lambda ax: histogram(ax, ratios, "ratios", 2), lambda ax: histogram(ax, logs, "logratios", 1))
print(f"100 ratios without any effect: mean {ratios.mean():.2f}, from {ratios.min():.3f} to {ratios.max():.1f}; {(ratios > 1).sum()} are above 1")
print(f"their logs: mean {logs.mean():.2f}, from {logs.min():.2f} to {logs.max():.2f}")


def written(ax, scale):
    for k in range(-5, 6):
        ax.text(k, 2.0**k, f"1/{2**-k}" if k < 0 else str(2**k), ha="center", va="center", fontsize=12)
    ax.axhline(1, color="black", linewidth=1)
    ax.set(yscale=scale, xlim=(-5.5, 5.5), ylim=(-1.5, 34) if scale == "linear" else (0.024, 42), xticks=[])


two_panels("log_symmetry.svg", lambda ax: written(ax, "linear"), lambda ax: written(ax, "log"))

# Test with ranks.
r = RandomR(779)
a, b = r.normal(25), r.normal(25)
wrong = a.copy()
wrong[:2] = 5, 7
methods = {"t-test": lambda u, v: ttest_ind(u, v, equal_var=False).pvalue, "Wilcoxon": lambda u, v: mannwhitneyu(u, v, method="exact").pvalue}
tests = pd.DataFrame([(what, f(a, b), f(wrong, b)) for what, f in methods.items()], columns=["what", "before", "after"])
for s in tests.itertuples():
    print(f"{s.what}: p-value {s.before:.4f} before the mistakes, {s.after:.4f} after them")

# See what the ranks do.
ranks = rankdata(np.concatenate([wrong, b]))
ws = (b < wrong[:, None]).sum(axis=1)


def observations(ax):
    ax.plot(np.repeat([1, 2], 25), np.concatenate([wrong, b]), "o", color="#1B9E77", markersize=4)
    ax.axhline(0, color="black", linewidth=1)
    ax.set(xlim=(0.5, 2.5), ylim=(-7.5, 7.5), xticks=[1, 2], ylabel="Observations")


def in_order(ax):
    ax.plot(np.repeat([1, 2], 25), ranks, "o", color="#1B9E77", markersize=5)
    for rank, below in zip(ranks, ws):
        ax.text(1.05, rank, str(below), va="center", fontsize=8)
    ax.set(xlim=(0.5, 2.5), xticks=[1, 2], ylabel="Ranks")


two_panels("rank_test.svg", observations, in_order)
z = (ws.mean() - 25 / 2) / np.sqrt(25 * 51 / 12 / 25)
by_normal = 2 * norm.sf(abs(z))
print(f"W = {ws.sum()} of {25 * 25} pairs; Z = {z:.3f}, p-value {by_normal:.4f} by the normal curve")

# Save the results.
summaries.to_csv("summaries.csv", index=False)
correlations.to_csv("correlations.csv", index=False)
pd.DataFrame([(what, v.mean(), np.median(v), v.min(), v.max()) for what, v in (("ratios", ratios), ("logs", logs))], columns=["what", "mean", "median", "smallest", "largest"]).to_csv("ratios.csv", index=False)
tests.to_csv("tests.csv", index=False)
pd.DataFrame({"number": range(1, 26), "value": wrong, "rank": ranks[:25], "below": ws}).to_csv("ranks.csv", index=False)
pd.DataFrame([("W", ws.sum()), ("Z", z), ("p-value by the normal curve", by_normal)], columns=["what", "value"]).to_csv("rank_test.csv", index=False)
print("saved summaries.csv correlations.csv ratios.csv tests.csv ranks.csv rank_test.csv")
