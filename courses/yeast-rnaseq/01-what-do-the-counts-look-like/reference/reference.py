"""The lesson in pandas, scipy and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)

# The counts of featureCounts: a column for the gene, five that describe it, and one for each sample.
raw = pd.read_csv("data/yeast_counts_all_chr.txt", sep="\t", comment="#", index_col="Geneid")
names = ["WT1", "WT2", "WT3", "MT1", "MT2", "MT3"]
group = ["WT", "WT", "WT", "MT", "MT", "MT"]
counts = raw.iloc[:, 5:].set_axis(names, axis=1)


def boxes(table, ylabel, file):
    """A box for each sample."""
    fig, ax = figure()
    ax.boxplot([table[n] for n in names], tick_labels=names)
    ax.set(xlabel="sample", ylabel=ylabel)
    save(fig, file)


# How do the counts come in?
print(counts.shape)
print(counts.head(6))

# How unequal are the counts?
boxes(counts, "reads", "counts.svg")
zeros = (counts == 0).sum()

# What do logarithms change?
logs = np.log2(counts + 0.5)
boxes(logs, "log2(reads + 0.5)", "logs.svg")
fig, ax = figure()
at = np.linspace(logs.min().min(), logs.max().max(), 400)
for name, kind in zip(names, group):
    ax.plot(at, gaussian_kde(logs[name])(at), color=COLORS[kind == "MT"], label=kind if name.endswith("1") else None)
ax.legend()
ax.set(xlabel="log2(reads + 0.5)", ylabel="density")
save(fig, "densities.svg")
q = logs.quantile([0.25, 0.5, 0.75])
pd.DataFrame({"sample": [f"log: {n}" for n in names], "lower": q.iloc[0].values, "median": q.iloc[1].values, "upper": q.iloc[2].values}).to_csv("quartiles.csv", index=False)

# Were all samples read equally often?
samples = pd.DataFrame({"sample": names, "group": group, "reads": counts.sum().values, "zeros": zeros.values})
print(samples)
fig, ax = figure()
ax.bar(samples["sample"], samples["reads"], color="#595959")
ax.set(xlabel="sample", ylabel="reads")
save(fig, "sizes.svg")
samples.to_csv("samples.csv", index=False)

# How long is the gene?
print("The factors of TMM come from edgeR; see the R program")

# Are these the numbers of the workshop?
# The workshop's own code gave the printed numbers; the BioLang program compares with them.
