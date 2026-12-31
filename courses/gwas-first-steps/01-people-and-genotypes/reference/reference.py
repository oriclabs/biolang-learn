"""The lesson in Python, written by us: who is in the study and whose data can be trusted, with numpy, pandas, scipy and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import gzip

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def draw(file, xlabel, ylabel, size=(4.8, 3.4)):
    plt.gcf().set_size_inches(*size)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.tight_layout()
    plt.savefig(file, dpi=200)
    plt.close()


def number(text):
    return float(text) if text != "." else np.nan


# What is in the file?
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
print(len(variants), "variants,", len(names), "people")
pd.DataFrame({"sample": names, "alternate": genotype[0], "reference": reference[0], "other": other[0], "depth": depth[0], "quality": quality[0]}).head(5).to_csv("first.csv", index=False)

# Who are these people?
places = ["AFR", "AMR", "EAS", "EUR", "SAS"]
pd.DataFrame({"place": places, "all": [(everyone["SuperPopulation"] == p).sum() for p in places], "here": [(people["SuperPopulation"] == p).sum() for p in places]}).to_csv("places.csv", index=False)
pd.DataFrame([{"people": who, "n": len(x), "mean": x.mean(), "sd": x.std(ddof=0), "min": x.min(), "max": x.max(), "sum": x.sum()}
              for who, x in (("all", everyone["CaffeineConsumption"]), ("with genotypes", people["CaffeineConsumption"]))]).to_csv("coffee.csv", index=False)

# Which letters change into which?
(variants["ref"] + ">" + variants["alt"]).value_counts().rename_axis("change").reset_index(name="variants").to_csv("changes.csv", index=False)

# How deep was each genotype read?
counts = pd.DataFrame({"depth": range(31), "genotypes": [(depth == d).sum() for d in range(31)]})
counts.to_csv("depth.csv", index=False)
plt.bar(counts["depth"], counts["genotypes"])
draw("depth.svg", "reads (DP)", "genotypes")

# Whose data can be trusted?
calls = 1 - np.isnan(genotype).mean(axis=0)
depths = np.nanmean(depth, axis=0)
kept = (depths >= 4) & (calls >= 0.97)
qualities = np.nanmean(quality, axis=0)
pd.DataFrame([dict(zip(["measure", "least", "quarter", "median", "three_quarters", "most"], [name, *np.quantile(x, [0, 0.25, 0.5, 0.75, 1])]))
              for name, x in (("call_rate", calls), ("depth", depths), ("quality", qualities))]).to_csv("spread.csv", index=False)
plt.hist(calls, bins=np.arange(0.875, 1.0051, 0.0025))
draw("call-rate.svg", "call rate", "people")
plt.hist(qualities, bins=np.arange(10, 73, 2))
draw("quality.svg", "mean quality (GQ)", "people")
for name, own, colour in (("no", ~kept, "#c44e52"), ("yes", kept, "#4c72b0")):
    plt.scatter(depths[own], calls[own], s=10, color=colour, label=name)
plt.axvline(4, linestyle="dashed", color="black", linewidth=0.8)
plt.axhline(0.97, linestyle="dashed", color="black", linewidth=0.8)
plt.legend(title="kept")
draw("depth-and-calls.svg", "mean depth", "call rate")
pd.DataFrame({"step": ["with genotypes", "depth of 4 or more", "and call rate of 0.97 or more"], "people": [len(kept), (depths >= 4).sum(), kept.sum()]}).to_csv("kept.csv", index=False)
