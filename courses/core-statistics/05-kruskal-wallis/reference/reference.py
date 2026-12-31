"""The lesson in pandas, scipy and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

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


def dunn(rows, by, value):
    """Dunn's test by its formula: the difference of two mean ranks over its standard error, with the correction for ties."""
    rank, n = rows[value].rank(), len(rows)
    ties = rows[value].value_counts()
    spread = n * (n + 1) / 12 - (ties**3 - ties).sum() / (12 * (n - 1))
    g = rank.groupby(rows[by]).agg(["mean", "size"])
    out = []
    for a, b in ((0, 1), (0, 2), (1, 2)):
        z = (g["mean"].iloc[b] - g["mean"].iloc[a]) / np.sqrt(spread * (1 / g["size"].iloc[a] + 1 / g["size"].iloc[b]))
        out.append({"pair": f"{g.index[b]} - {g.index[a]}", "z": z, "p": 2 * stats.norm.sf(abs(z))})
    # Holm: the smallest p times 3, the next times 2, the largest as it is, never smaller than the one before.
    p = np.array([o["p"] for o in out])
    order = np.argsort(p)
    held = np.minimum(1, np.maximum.accumulate(p[order] * [3, 2, 1]))
    for k, h in zip(order, held):
        out[k]["p_holm"] = h
    return pd.DataFrame(out)


def groups(rows, by, value):
    return [g[value].to_numpy() for _, g in rows.groupby(by)]


# How rough are monkeys to those they know?
monkeys = pd.read_csv("data/CS2-spidermonkey.csv", keep_default_na=False)
summary = monkeys.groupby("familiarity")["aggression"].agg(n="size", median="median", mean="mean", sd="std").reset_index()
summary.to_csv("summary.csv", index=False)
print(summary)
boxes(monkeys, "familiarity", "aggression", "monkeys_box.svg")

# What does the test assume?
known = groups(monkeys, "familiarity", "aggression")
print(stats.levene(*known))

# Does familiarity matter?
print(stats.kruskal(*known))
mean_ranks = monkeys["aggression"].rank().groupby(monkeys["familiarity"]).mean().rename("mean_rank").reset_index()
mean_ranks.to_csv("ranks.csv", index=False)
print(mean_ranks)

# Which groups differ?
pairs = dunn(monkeys, "familiarity", "aggression")
pairs.to_csv("pairs.csv", index=False)
print(pairs)

# And the lobsters, by their ranks?
foods = groups(pd.read_csv("data/CS2-lobsters.csv"), "diet", "weight")
tests = pd.DataFrame([("monkeys: Levene", *stats.levene(*known)), ("monkeys: Kruskal-Wallis", *stats.kruskal(*known)),
                      ("lobsters: Levene", *stats.levene(*foods)), ("lobsters: Kruskal-Wallis", *stats.kruskal(*foods))], columns=["test", "statistic", "p"])
tests.to_csv("tests.csv", index=False)
print(tests)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
