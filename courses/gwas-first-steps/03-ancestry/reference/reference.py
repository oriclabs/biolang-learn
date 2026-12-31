"""The lesson in Python, written by us: ancestry, and the study done right, with numpy, pandas, scipy and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import gzip

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln


def draw(file, xlabel, ylabel, size=(4.8, 3.4)):
    plt.gcf().set_size_inches(*size)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.tight_layout()
    plt.savefig(file, dpi=200)
    plt.close()


def number(text):
    return float(text) if text != "." else np.nan


def exact(rr, het, aa):
    """The exact test of Hardy-Weinberg equilibrium with the mid-p correction, from all possible numbers of heterozygotes."""
    n, rare = rr + het + aa, 2 * min(rr, aa) + het
    h = np.arange(rare % 2, rare + 1, 2)
    x = h * np.log(2) - gammaln(h + 1) - gammaln((rare - h) / 2 + 1) - gammaln(n - h - (rare - h) / 2 + 1)
    p = np.exp(x - x.max())
    p /= p.sum()
    own = p[het // 2]
    same = abs(p - own) <= own * 1e-9
    return p[(p < own) & ~same].sum() + p[same].sum() / 2


def scan(covariates):
    """A linear model for each variant; a missing genotype gets the mean of the others."""
    trait = people["CaffeineConsumption"].to_numpy(float)
    basis, _ = np.linalg.qr(np.column_stack([np.ones(len(trait)), *covariates]))
    g = np.where(np.isnan(genotypes), np.nanmean(genotypes, axis=1, keepdims=True), genotypes)
    varies = g.std(axis=1) > 0
    # What the covariates explain is taken from both sides, which leaves the same slope.
    g, y = g[varies] - g[varies] @ basis @ basis.T, trait - basis @ (basis.T @ trait)
    free = len(trait) - basis.shape[1] - 1
    size = (g ** 2).sum(axis=1)
    beta = g @ y / size
    error = np.sqrt((y @ y - beta ** 2 * size) / free / size)
    t = variants.loc[varies, ["variant", "chrom", "pos"]].copy()
    t["beta"], t["std_error"], t["t"], t["p_value"] = beta, error, beta / error, 2 * stats.t.sf(abs(beta / error), free)
    return t


def inflation(p):
    return np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1)


def best_of(t):
    return t.sort_values("p_value")[["variant", "beta", "std_error", "t", "p_value"]].head(10)


def manhattan(t, file):
    start, ticks, labels = 0, [], []
    for i, (name, own) in enumerate(t.groupby("chrom", sort=False)):
        plt.scatter(own["pos"] + start, -np.log10(own["p_value"]), s=3, color=["#4c72b0", "#dd8452"][i % 2])
        ticks.append(start + own["pos"].max() / 2)
        labels.append(name)
        start += own["pos"].max()
    plt.axhline(-np.log10(5e-8), linestyle="dashed", color="black", linewidth=0.8)
    plt.xticks(ticks, labels, fontsize=6)
    draw(file, "chromosome", "-log10 p", (7, 3.4))


def qq(p, file):
    expected = -np.log10(np.arange(1, len(p) + 1) / (len(p) + 1))
    plt.plot(expected, expected, color="red")
    plt.scatter(expected, -np.log10(np.sort(p)), s=4)
    draw(file, "expected -log10 p", "observed -log10 p", (3.8, 3.6))


# Repeat the checks of lesson 2
names, rows, genotype, reference, other, depth, quality = [], [], [], [], [], [], []
kinds = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}
with gzip.open("data/1kg.vcf.bgz", "rt") as file:
    for line in file:
        if line.startswith("##"):
            continue
        words = line.rstrip("\n").split("\t")
        if line.startswith("#"):
            names = words[9:]
            continue
        rows.append((":".join([words[0], words[1], words[3], words[4]]), words[0], int(words[1]), words[3], words[4], words[7]))
        cells = [cell.split(":") for cell in words[9:]]
        reads = [(c[1] + ",.").split(",") for c in cells]
        genotype.append([kinds.get(c[0], np.nan) for c in cells])
        reference.append([number(r[0]) for r in reads])
        other.append([number(r[1]) for r in reads])
        depth.append([number(c[2]) for c in cells])
        quality.append([number(c[3]) for c in cells])
variants = pd.DataFrame(rows, columns=["variant", "chrom", "pos", "ref", "alt", "info"])
genotype, reference, other, depth, quality = map(np.array, (genotype, reference, other, depth, quality))
everyone = pd.read_csv("data/1kg_annotations.txt", sep="\t")
people = everyone.set_index("Sample").loc[names].reset_index()
calls = 1 - np.isnan(genotype).mean(axis=0)
depths = np.nanmean(depth, axis=0)
kept = (depths >= 4) & (calls >= 0.97)
with np.errstate(invalid="ignore"):
    share = other / (reference + other)
fits = ((genotype == 0) & (share <= 0.1)) | ((genotype == 1) & (share >= 0.25) & (share <= 0.75)) | ((genotype == 2) & (share >= 0.9))
known = ~np.isnan(genotype) & ~np.isnan(reference + other)
wrong = (known & ~fits)[:, kept]
before = genotype[:, kept]
after = np.where((known & fits)[:, kept], before, np.nan)
counts = [(after == k).sum(axis=1) for k in range(3)]
frequency = (counts[1] + 2 * counts[2]) / (2 * sum(counts))
balance = np.array([exact(*c) for c in zip(*counts)])
common = frequency > 0.01
usable = common & (balance > 1e-6)
genotypes = after[usable]
variants = variants[usable].reset_index(drop=True)
people = people[kept].reset_index(drop=True)

# What do the genotypes say about ancestry?
middle = np.nanmean(genotypes, axis=1, keepdims=True)
varies = ((middle > 0) & (middle < 2))[:, 0]
m = middle[varies]
z = np.nan_to_num((genotypes[varies] - m) / np.sqrt(m * (1 - m / 2) * varies.sum())).T
u, sizes, _ = np.linalg.svd(z, full_matrices=False)
# The sign of a component is arbitrary.
scores = u[:, :10] * sizes[:10]
pd.DataFrame({"component": range(1, 11), "eigenvalue": sizes[:10] ** 2}).to_csv("components.csv", index=False)
places = ["AFR", "AMR", "EAS", "EUR", "SAS"]
for place in places:
    own = people["SuperPopulation"] == place
    plt.scatter(scores[own, 0], scores[own, 1], s=10, label=place)
plt.legend()
draw("ancestry.svg", "component 1", "component 2")
people.groupby("SuperPopulation")["CaffeineConsumption"].agg(["size", "mean"]).reset_index().set_axis(["place", "people", "coffee"], axis=1).to_csv("coffee.csv", index=False)

# Test again, with ancestry in the model
first = scan([])
second = scan([people["isFemale"].to_numpy(float), *scores[:, :3].T])
best_of(second).to_csv("best.csv", index=False)
pd.DataFrame([{"model": name, "below_5e_8": (t["p_value"] < 5e-8).sum(), "below_0_05": (t["p_value"] < 0.05).sum(), "inflation": inflation(t["p_value"])}
              for name, t in (("genotype alone", first), ("with sex and three components", second))]).to_csv("models.csv", index=False)
qq(second["p_value"].to_numpy(), "qq.png")
manhattan(second, "manhattan.png")

# What is behind the best variant?
name = best_of(second)["variant"].iloc[0]
g = genotypes[variants.index[variants["variant"] == name][0]]
coffee = people["CaffeineConsumption"].to_numpy()
pd.DataFrame({"alternate": range(3), "people": [(g == k).sum() for k in range(3)], "coffee": [coffee[g == k].mean() for k in range(3)]}).to_csv("lead.csv", index=False)
plt.boxplot([coffee[g == k] for k in range(3)], tick_labels=["0", "1", "2"])
draw("lead.svg", f"alternate alleles of {name}", "coffee")

# Count by people and by variants
mixed = []
for place in places:
    het = (genotypes[:, people["SuperPopulation"] == place] == 1).sum(axis=1)
    for chromosome in variants["chrom"].unique():
        mixed.append({"group": f"{place}:{chromosome}", "place": place, "chromosome": chromosome, "mixed": het[variants["chrom"] == chromosome].sum()})
pd.DataFrame(mixed).to_csv("mixed.csv", index=False)
published = variants["info"].str.extract(r"(?:^|;)AF=([^;,]+)")[0].astype(float).to_numpy()
quality, depth = quality[usable][:, kept], depth[usable][:, kept]
bins = []
for label, low, high in (("below 1%", 0, 0.01), ("1% to 5%", 0.01, 0.05), ("above 5%", 0.05, 2)):
    for hair in (False, True):
        cells = np.ix_((published >= low) & (published < high), people["PurpleHair"] == hair)
        there = ~np.isnan(genotypes[cells])
        bins.append({"group": label + ", " + ("purple hair" if hair else "other hair"), "quality": np.nanmean(quality[cells][there]), "depth": np.nanmean(depth[cells][there])})
pd.DataFrame(bins).to_csv("bins.csv", index=False)
