"""The lesson in Python, written by us: permutation tests, with numpy, pandas, scipy and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import itertools
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

rng = np.random.default_rng(2602)


def draw(file, xlabel, ylabel):
    plt.gcf().set_size_inches(4.8, 3.4)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.tight_layout()
    plt.savefig(file)
    plt.close()


def boxes(groups, values, file, xlabel, ylabel):
    plt.boxplot(values, tick_labels=groups, widths=0.6)
    for i, v in enumerate(values):
        plt.scatter(i + 1 + rng.uniform(-0.1, 0.1, len(v)), v, color="black", s=12)
    draw(file, xlabel, ylabel)


# Look at the two groups
mice = pd.read_csv("data/mice_weight.csv")
diets = ["control", "highfat"]
weights = [mice["weight"][mice["diet"] == d].to_numpy() for d in diets]
boxes(diets, weights, "mice.svg", "diet", "weight (g)")

# How large is the difference?
means, spreads = [w.mean() for w in weights], [stats.iqr(w) for w in weights]
heavier, wider = means[1] - means[0], spreads[1] - spreads[0]
pd.DataFrame({"diet": diets, "mice": 12, "mean": means, "iqr": spreads}).to_csv("groups.csv", index=False)


# Shuffle the labels
def shuffled(values, measure, times):
    mixed = rng.permuted(np.tile(values, (times, 1)), axis=1)
    return measure(mixed[:, 12:]) - measure(mixed[:, :12])


def as_far(found, seen):
    """Differences that are equal in theory may differ in the last digit, hence the small margin."""
    return int((np.abs(found) >= abs(seen) - 1e-9).sum())


by_mean = shuffled(mice["weight"], lambda x: x.mean(1), 1000)
plt.hist(by_mean, bins=np.arange(-6.125, 6.2, 0.25))
plt.axvline(heavier, color="blue", linewidth=2)
draw("shuffles.svg", "difference of the means after a shuffle (g)", "shuffles")

# Go through every split
cents = np.sort((mice["weight"] * 100).round().astype(int))
halves = cents[np.fromiter(itertools.chain.from_iterable(itertools.combinations(range(24), 12)), dtype=np.int8).reshape(-1, 12)]
splits = len(halves)
apart = np.abs(2 * halves.sum(1) - cents.sum())

# Compare something other than the mean
by_range = shuffled(mice["weight"], lambda x: stats.iqr(x, axis=1), 1000)
ranges = 3 * halves[:, 8] + halves[:, 9] - halves[:, 2] - 3 * halves[:, 3]
gaps = np.abs(ranges - ranges[::-1])

# Choose a measure that fits the data
rats = pd.read_csv("data/rats_wheel.csv")
times = [rats["time"][rats["group"] == g].to_numpy() for g in ("control", "treatment")]
boxes(["control", "treatment"], times, "rats.svg", "group", "time on the wheel (s)")
stayed = [int((t == 300).sum()) for t in times]
fewer = (stayed[1] - stayed[0]) / 12
pd.DataFrame({"group": ["control", "treatment"], "rats": 12, "stayed": stayed, "share": [s / 12 for s in stayed], "median": [np.median(t) for t in times]}).to_csv("rats.csv", index=False)
by_share = shuffled(rats["time"], lambda x: (x == 300).mean(1), 1000)

# Ties count
ways = pd.DataFrame([{"first": k, "second": 19 - k, "difference": (19 - 2 * k) / 12, "splits": math.comb(19, k) * math.comb(5, 12 - k)} for k in range(7, 13)])
ways.to_csv("ways.csv", index=False)
plt.bar(ways["difference"], ways["splits"], width=0.15)
for x in (fewer, -fewer):
    plt.axvline(x, color="blue", linewidth=2)
draw("ways.svg", "difference of the shares", "splits")
off = ways["difference"].abs()
exact = pd.DataFrame({"measure": ["mean weight", "range of weights", "share of rats"], "observed": [heavier, wider, fewer],
                      "at_least": [(apart >= round(1200 * heavier)).sum(), (gaps >= round(400 * wider)).sum(), ways["splits"][off >= abs(fewer) - 1e-9].sum()],
                      "larger": [(apart > round(1200 * heavier)).sum(), (gaps > round(400 * wider)).sum(), ways["splits"][off > abs(fewer) + 1e-9].sum()], "splits": splits})
exact["p"] = exact["at_least"] / splits
exact.to_csv("exact.csv", index=False)
print(stats.fisher_exact([stayed, [12 - s for s in stayed]]).pvalue)
found = [as_far(by_mean, heavier), as_far(by_range, wider), as_far(by_share, fewer)]
pd.DataFrame({"measure": exact["measure"], "shuffles": 1000, "p": [(n + 1) / 1001 for n in found]}).to_csv("shuffled.csv", index=False)

# How many shuffles are enough?
p = exact["p"][0]
pd.DataFrame([{"shuffles": n, "error": 100 * math.sqrt(p * (1 - p) / n)} for n in (100, 1000, 10000, 100000)]).to_csv("precision.csv", index=False)
