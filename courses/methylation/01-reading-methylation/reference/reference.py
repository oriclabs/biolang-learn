"""The lesson in Python, written by us: reading calls of methylation, with numpy, pandas, scipy and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def draw(file, xlabel, ylabel, size=(4.8, 3.4)):
    plt.gcf().set_size_inches(*size)
    if xlabel is not None:
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
    plt.tight_layout()
    plt.savefig(file)
    plt.close()


def read_calls(name, least):
    d = pd.read_csv(f"data/{name}.myCpG.txt", sep="\t")
    d = d[d["coverage"] >= least].copy()
    d["cs"] = np.floor(d["coverage"] * d["freqC"] / 100 + 0.5).astype(int)
    d["ts"] = np.floor(d["coverage"] * d["freqT"] / 100 + 0.5).astype(int)
    d["site"] = d["chrBase"] + d["strand"]
    return d


# What is in a file of calls?
names = ["test1", "test2", "control1", "control2"]
print(pd.read_csv("data/test1.myCpG.txt", sep="\t").head())
samples = {name: read_calls(name, 10) for name in names}
pd.DataFrame([{"sample": n, "sites": len(s), "reads": s["coverage"].sum(), "median_reads": s["coverage"].median()} for n, s in samples.items()]).to_csv("samples.csv", index=False)

# How methylated are the sites?
shares = {name: 100 * s["cs"] / s["coverage"] for name, s in samples.items()}
pd.DataFrame([{"sample": n, "quarter": x.quantile(0.25), "median": x.median(), "mean": x.mean(), "three_quarters": x.quantile(0.75), "below_20": 100 * (x < 20).mean(), "above_80": 100 * (x > 80).mean()}
              for n, x in shares.items()]).to_csv("shares.csv", index=False)
bins = []
for i, name in enumerate(names):
    counts = np.bincount(np.floor(np.minimum(shares[name], 99.999) / 5).astype(int), minlength=20)
    own = pd.DataFrame({"bin": [f"{name} {5 * b}" for b in range(20)], "sample": name, "share": 5 * np.arange(20) + 2.5, "percent": 100 * counts / len(shares[name])})
    bins.append(own)
    plt.subplot(2, 2, i + 1, title=name, xlabel="methylated reads (%)", ylabel="sites (%)")
    plt.bar(own["share"], own["percent"], width=4.5)
draw("shares.svg", None, None, (5.6, 4.6))
pd.concat(bins).to_csv("bins.csv", index=False)

# How often was each site read?
for i, name in enumerate(names):
    plt.subplot(2, 2, i + 1, title=name, xlabel="log10 of reads", ylabel="sites")
    plt.hist(np.log10(samples[name]["coverage"]), bins=np.arange(0.95, 3.3, 0.1))
draw("reads.svg", None, None, (5.6, 4.6))

# Which sites do we drop?
kept = []
for name, s in samples.items():
    limit = s["coverage"].quantile(0.999)
    kept.append({"sample": name, "all": len(read_calls(name, 0)), "ten_reads": len(s), "limit": limit, "kept": (s["coverage"] <= limit).sum()})
pd.DataFrame(kept).to_csv("kept.csv", index=False)
