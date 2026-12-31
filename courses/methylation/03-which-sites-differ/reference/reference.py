"""The lesson in Python, written by us: a test for each site, with numpy, pandas, scipy and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import special, stats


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


def test_sites(cs, ts):
    """Is a model with the group better than one without? The likelihood ratio of two binomial models, for each row."""
    n = cs + ts
    of_groups = np.column_stack([cs[:, :2].sum(1) / n[:, :2].sum(1)] * 2 + [cs[:, 2:].sum(1) / n[:, 2:].sum(1)] * 2)
    of_all = np.repeat((cs.sum(1) / n.sum(1))[:, None], 4, axis=1)
    fit = lambda share: (special.xlogy(cs, share) + special.xlogy(n - cs, 1 - share)).sum(1)
    chi2 = np.maximum(2 * (fit(of_groups) - fit(of_all)), 0)
    spread = n * of_groups * (1 - of_groups)
    scatter = np.divide((cs - n * of_groups) ** 2, spread, out=np.zeros(n.shape), where=spread > 0).sum(1) / 2
    return pd.DataFrame({"difference": 100 * (of_groups[:, 0] - of_groups[:, 2]), "chi2": chi2, "p": stats.chi2.sf(chi2, 1), "scatter": scatter})


names = ["test1", "test2", "control1", "control2"]
samples = [read_calls(name, 10) for name in names]
shared = samples[0]
for other in samples[1:]:
    shared = shared[shared["site"].isin(other["site"])]
shared = shared.sort_values("base", kind="stable")
keys, base = shared["site"].to_numpy(), shared["base"].to_numpy()
cs = np.column_stack([s.set_index("site").loc[keys, "cs"] for s in samples])
ts = np.column_stack([s.set_index("site").loc[keys, "ts"] for s in samples])

# Test one site
print(test_sites(cs[4:5], ts[4:5]))

# Test all sites
results = test_sites(cs, ts)
results.insert(0, "site", keys)
results["base"] = base
unchanged = 0.592173
results["q"] = stats.false_discovery_control(results["p"]) * unchanged
results.sort_values("p").head(20)[["site", "difference", "p", "q"]].to_csv("best.csv", index=False)
rules = [("p below 0.01", results["p"]), ("adjusted p below 0.01", stats.false_discovery_control(results["p"])), ("q below 0.01, as in the guide", results["q"])]
pd.DataFrame([{"rule": label, "more": ((q < 0.01) & (results["difference"] >= 25)).sum(), "less": ((q < 0.01) & (results["difference"] <= -25)).sum()} for label, q in rules]).to_csv("rules.csv", index=False)
more, less = (results["q"] < 0.01) & (results["difference"] >= 25), (results["q"] < 0.01) & (results["difference"] <= -25)
for label, own, colour in (("less", less, "#4c72b0"), ("more", more, "#c44e52"), ("neither", ~more & ~less, "#999999")):
    plt.scatter(results["difference"][own], -np.log10(results["q"][own].clip(1e-60)), s=8, color=colour, label=label)
plt.legend(title="kind")
draw("volcano.svg", "difference in methylation (%)", "-log10 q")

# Do the replicates agree?
scatter = results["scatter"]
pd.DataFrame({"what": ["sites", "scatter above 1", "scatter above 4", "median scatter"], "value": [len(scatter), (scatter > 1).sum(), (scatter > 4).sum(), scatter.median()]}).to_csv("agreement.csv", index=False)
strict = stats.f.sf(results["chi2"] / scatter.clip(1), 1, 2)
pd.DataFrame({"rule": ["p below 0.01 without a correction", "p below 0.01 with the scatter of replicates"], "sites": [(results["p"] < 0.01).sum(), (strict < 0.01).sum()]}).to_csv("strict.csv", index=False)

# Look at windows instead of sites
tables = []
for name in names:
    d = read_calls(name, 3)
    d["start"] = (d["base"] - 1) // 1000 * 1000 + 1
    t = d.groupby("start").agg(sites=("site", "size"), reads=("coverage", "sum"), cs=("cs", "sum"), ts=("ts", "sum"))
    tables.append(t[t["sites"] >= 10])
pd.DataFrame([{"sample": n, "windows": len(t), "sites": t["sites"].sum(), "share": 100 * t["cs"].sum() / (t["cs"].sum() + t["ts"].sum())} for n, t in zip(names, tables)]).to_csv("windows.csv", index=False)
all_four = [s for s in tables[0].index if all(s in t.index for t in tables)]
tested = test_sites(*(np.column_stack([t.loc[all_four, c] for t in tables]) for c in ("cs", "ts")))
tested.assign(start=all_four)[["start", "difference", "p"]].to_csv("window-tests.csv", index=False)
