"""The lesson in Python, written by us: the same sites in four samples, with numpy, pandas, scipy and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster import hierarchy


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


names = ["test1", "test2", "control1", "control2"]

# Which sites do all samples share?
samples = [read_calls(name, 10) for name in names]
shared = samples[0]
for other in samples[1:]:
    shared = shared[shared["site"].isin(other["site"])]
shared = shared.sort_values("base", kind="stable")
keys, base = shared["site"].to_numpy(), shared["base"].to_numpy()
cs = np.column_stack([s.set_index("site").loc[keys, "cs"] for s in samples])
ts = np.column_stack([s.set_index("site").loc[keys, "ts"] for s in samples])
pd.DataFrame({"samples": names + ["in all four"], "sites": [len(s) for s in samples] + [len(keys)]}).to_csv("sites.csv", index=False)

# How alike are the samples?
percent = 100 * cs / (cs + ts)
together = np.corrcoef(percent.T)
pd.DataFrame(together, columns=names).assign(sample=names)[["sample", *names]].to_csv("alike.csv", index=False)
for i, (a, b) in enumerate([(0, 1), (2, 3), (0, 2), (1, 3)]):
    plt.subplot(2, 2, i + 1, title=f"r = {together[a, b]:.3f}", xlabel=names[a], ylabel=names[b])
    plt.scatter(percent[:, a], percent[:, b], s=8, alpha=0.3)
draw("pairs.svg", None, None, (5.6, 5.2))

# Which samples belong together?
# Ward's rule on plain distances (R's "ward.D"): scipy squares them, so it gets their roots and its heights are squared.
joined = hierarchy.linkage(np.sqrt((1 - together)[np.triu_indices(4, 1)]), "ward")
pd.DataFrame({"step": range(1, 4), "height": joined[:, 2] ** 2, "samples": joined[:, 3].astype(int)}).to_csv("joins.csv", index=False)

# What separates them?
standard = (percent - percent.mean(0)) / percent.std(0, ddof=1)
_, sizes, weights = np.linalg.svd(standard, full_matrices=False)
parts = 100 * sizes ** 2 / (sizes ** 2).sum()
pd.DataFrame({"component": range(1, 5), "percent": parts}).to_csv("components.csv", index=False)
plt.bar(range(1, 5), parts)
draw("components.svg", "component", "differences explained (%)")
for name, own in (("control", [2, 3]), ("test", [0, 1])):
    plt.scatter(weights[1, own], weights[2, own], label=name)
plt.legend(title="group")
draw("places.svg", "component 2", "component 3")

# Could a batch be behind it?
age = [19, 34, 23, 40]
pd.DataFrame([{"component": k + 1, "batch_p": stats.mannwhitneyu(w[:2], w[2:], method="exact").pvalue, "age_p": stats.pearsonr(w, age).pvalue} for k, w in enumerate(weights)]).to_csv("linked.csv", index=False)
