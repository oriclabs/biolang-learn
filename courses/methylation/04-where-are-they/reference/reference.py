"""The lesson in Python, written by us: genes and islands around the sites that differ, with numpy, pandas, scipy and matplotlib.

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
results = test_sites(cs, ts)
results.insert(0, "site", keys)
results["base"] = base
unchanged = 0.592173
results["q"] = stats.false_discovery_control(results["p"]) * unchanged

# Take the sites that differ
hits = results[(results["q"] < 0.01) & (results["difference"].abs() > 25)]
print(len(hits), "sites")

# Which parts of genes are they in?
genes = pd.read_csv("data/refseq.hg18.bed.txt", sep="\t", header=None)
genes = genes[genes[0] == "chr21"]
exons, introns, promoters, starts = [], [], [], []
for g in genes.itertuples(index=False):
    sizes, begins = ([int(x) for x in g[k].strip(",").split(",")] for k in (10, 11))
    own = [(g[1] + b + 1, g[1] + b + s) for b, s in zip(begins, sizes)]
    exons += own
    introns += [(a[1] + 1, b[0] - 1) for a, b in zip(own, own[1:])]
    starts.append(g[1] if g[5] == "+" else g[2])
    promoters.append((starts[-1] - 1000, starts[-1] + 1000))


def inside(places, bases):
    places = np.array(places)
    return np.array([((b >= places[:, 0]) & (b <= places[:, 1])).any() for b in bases])


promoter, exon, intron = (inside(p, hits["base"]) for p in (promoters, exons, introns))
neither = ~promoter & ~exon & ~intron
overlap = pd.DataFrame({"part": ["promoter", "exon", "intron", "neither"], "any": [100 * x.mean() for x in (promoter, exon, intron, neither)],
                        "first": [100 * x.mean() for x in (promoter, exon & ~promoter, intron & ~exon & ~promoter, neither)]})
overlap.to_csv("genes.csv", index=False)
plt.bar(overlap["part"], overlap["first"])
draw("genes.svg", "", "sites that differ (%)")

# How far is the next gene start?
# Both ends are counted, so a site on the start itself has distance 1.
distance = np.array([np.abs(b - np.array(starts)).min() + 1 for b in hits["base"]])
pd.DataFrame({"site": hits["site"], "distance": distance}).to_csv("nearest.csv", index=False)
plt.hist(np.log10(distance), bins=np.arange(0.625, 5.7, 0.25))
draw("distances.svg", "log10 of the distance to a gene start", "sites that differ")

# Are they in CpG islands?
islands = pd.read_csv("data/cpgi.hg18.bed.txt", sep="\t", header=None)
islands = islands[islands[0] == "chr21"][[1, 2]].to_numpy() + [1, 0]


def count_places(bases):
    island = inside(islands, bases)
    shore = inside(islands + [-2000, 2000], bases) & ~island
    return [100 * x.mean() for x in (island, shore, ~island & ~shore)]


t = pd.DataFrame({"place": ["island", "shore", "elsewhere"], "differ": count_places(hits["base"]), "all": count_places(results["base"]),
                  "more": count_places(hits["base"][hits["difference"] > 0]), "less": count_places(hits["base"][hits["difference"] < 0])})
t.to_csv("islands.csv", index=False)
plt.bar(np.arange(3) - 0.2, t["all"], width=0.4, label="all sites")
plt.bar(np.arange(3) + 0.2, t["differ"], width=0.4, label="sites that differ")
plt.xticks(range(3), t["place"])
plt.legend()
draw("islands.svg", "", "sites (%)")

# How methylated is each promoter?
one = samples[0]
covered = []
for a in sorted({p[0] for p in promoters}):
    own = one[(one["base"] >= a) & (one["base"] <= a + 2000)]
    if len(own):
        covered.append({"from": a, "sites": len(own), "reads": own["coverage"].sum(), "cs": own["cs"].sum(), "ts": own["ts"].sum()})
pd.DataFrame(covered).to_csv("promoters.csv", index=False)
