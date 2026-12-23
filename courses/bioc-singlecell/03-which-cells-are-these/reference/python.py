# The same steps in Python. SingleR and AUCell have no Python version in use here, so both methods are written out.
import random, igraph, numpy as np, pandas as pd, rdata, scanpy as sc, scipy.sparse as sp, matplotlib
from scipy.stats import rankdata
from statsmodels.nonparametric.smoothers_lowess import lowess
matplotlib.use("Agg")
import matplotlib.pyplot as plt


class Object:
    def __init__(self, fields):
        self.__dict__.update(fields)


def plain(obj, attrs):
    return Object(attrs)


kinds = {k: plain for k in ("dgTMatrix", "dgCMatrix", "DataFrame", "DFrame", "SimpleList")}


def read(path):
    return rdata.read_rds(path, constructor_dict={**rdata.conversion.DEFAULT_CLASS_MAP, **kinds})


def cells_by_genes(path):
    m = read(path)
    shape = tuple(int(n) for n in m.Dim)
    if hasattr(m, "j"):
        return sp.coo_matrix((m.x, (m.i, m.j)), shape=shape).T.tocsr()
    return sp.csc_matrix((m.x, m.i, m.p), shape=shape).T.tocsr()


def r_sample(seed, count, wanted):
    """What R draws with set.seed(seed); sample(count, wanted)."""
    s = seed
    for _ in range(51):
        s = (69069 * s + 1) % 2**32
    words = []
    for _ in range(624):
        s = (69069 * s + 1) % 2**32
        words.append(s)
    state = np.random.RandomState()
    state.set_state(("MT19937", np.array(words, dtype=np.uint32), 624))
    word = lambda: int(state.randint(0, 2**32, dtype=np.uint32))
    pool, out = list(range(count)), []
    for left in range(count, count - wanted, -1):
        bits = (left - 1).bit_length()
        while True:
            value = 0
            for _ in range(0, bits, 16):
                value = value * 65536 + (word() >> 16)
            value &= (1 << bits) - 1
            if value < left:
                break
        out.append(pool[value])
        pool[value] = pool[left - 1]
    return np.array(out)


def lognorm(m):
    total = np.asarray(m.sum(axis=1)).ravel()
    out = sp.diags(total.mean() / total) @ m
    out.data = np.log2(out.data + 1)
    return out.tocsr()


def save(table, file):
    table.to_csv(file, index=False)


def finish(file):
    plt.savefig(file, dpi=100, bbox_inches="tight")
    plt.close("all")


# Load the cells.
genes = read("data/genes.rds").listData
symbol = np.array(genes["SYMBOL"]).astype(str)
facts = read("data/cells-5.rds").listData
chosen = r_sample(123, len(facts["cell"]), 1000)
counts = cells_by_genes("data/counts-5.rds")[chosen]
name = np.array(facts["cell"]).astype(str)[chosen]
known = np.array(facts["celltype.mapped"]).astype(str)[chosen]
logs = lognorm(counts)
X = logs.toarray()
mean, variance = X.mean(axis=0), X.var(axis=0, ddof=1)
fit = mean >= 0.1
curve = lowess(variance[fit] ** 0.25, mean[fit], frac=0.3, it=3, delta=0.01 * np.ptp(mean[fit]))
usual = np.where(fit, np.interp(mean, curve[:, 0], curve[:, 1]) ** 4, mean / 0.1 * curve[0, 1] ** 4)
residual = variance - usual
hvg = np.sort(np.argsort(-residual, kind="stable")[: min(4000, (residual > 0).sum())])
adata = sc.AnnData(X[:, hvg], obs=pd.DataFrame({"known": known}, index=name))
sc.pp.pca(adata, n_comps=25)


# Group the cells.
def graph(points, k):
    """Cells joined by the neighbours they share, weighed by the ranks of those neighbours."""
    far = ((points[:, None, :] - points[None, :, :]) ** 2).sum(axis=2)
    near = np.argsort(far, axis=1, kind="stable")[:, : k + 1]
    rank = np.full(far.shape, 10**6)
    np.put_along_axis(rank, near, np.arange(k + 1)[None, :], axis=1)
    edges, weights = [], []
    for a in range(len(points)):
        sums = (rank[a][near[a]] + rank[:, near[a]]).min(axis=1)
        for b in np.flatnonzero(sums[:a] < 10**6):
            edges.append((a, b))
            weights.append(max(k - sums[b] / 2, 1e-6))
    return igraph.Graph(len(points), edges, edge_attrs={"weight": weights})


def numbered(found):
    order = {c: i + 1 for i, c in enumerate(dict.fromkeys(found))}
    return np.array([order[c] for c in found])


random.seed(1)
ten, thirty = graph(adata.obsm["X_pca"], 10), graph(adata.obsm["X_pca"], 30)
cluster = numbered(ten.community_multilevel(weights="weight").membership)
cluster_30 = numbered(thirty.community_multilevel(weights="weight").membership)
cluster_leiden = numbered(ten.community_leiden("modularity", weights="weight", resolution=0.5, n_iterations=-1).membership)
ways = pd.DataFrame({"way": ["louvain_10", "louvain_30", "leiden"], "clusters": [c.max() for c in (cluster, cluster_30, cluster_leiden)]})
print(ways.to_string(index=False))
save(ways, "ways.csv")
save(pd.DataFrame({"cell": name, "cluster": cluster, "known": known}), "clusters.csv")
sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_pca")
sc.tl.umap(adata, min_dist=0.1, random_state=111)
for file, found in (("clusters", cluster), ("clusters_30", cluster_30), ("clusters_leiden", cluster_leiden)):
    adata.obs["cluster"] = pd.Categorical(found)
    sc.pl.umap(adata, color="cluster", show=False)
    finish(f"{file}.png")


# Find the genes that mark a cluster.
def effects(values, groups):
    """AUC and Cohen's d of each group against each other one, for every gene: genes x groups x groups."""
    levels = np.unique(groups)
    member = np.array([groups == g for g in levels]).astype(float)
    sizes = member.sum(axis=1)
    auc = np.empty((values.shape[1], len(levels), len(levels)))
    for g in range(values.shape[1]):
        _, level = np.unique(values[:, g], return_inverse=True)
        seen = np.array([np.bincount(level, weights=m, minlength=level.max() + 1) for m in member])
        below = np.cumsum(seen, axis=1) - seen / 2
        auc[g] = seen @ below.T / np.outer(sizes, sizes)
    means = member @ values / sizes[:, None]
    spread = np.array([values[groups == g].var(axis=0, ddof=1) for g in levels])
    both = np.sqrt((spread[:, None] + spread[None]) / 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = np.where(both > 0, (means[:, None] - means[None]) / both, 0)
    return levels, means, auc, d.transpose(2, 0, 1)


levels, means, auc, _ = effects(X, cluster)
others = np.arange(len(levels)) != 0
score = auc[:, 0, others].mean(axis=1)
top = np.argsort(-score, kind="stable")[:6]
marks = pd.DataFrame({"gene": symbol[top], "mean": means[0, top], "auc": score[top]})
print(marks.to_string(index=False))
save(marks, "markers.csv")
fig, axes = plt.subplots(3, 2, figsize=(10, 10))
for ax, g in zip(axes.ravel(), top):
    ax.violinplot([X[cluster == c, g] for c in levels], positions=levels, showextrema=False)
    ax.plot(cluster + np.random.default_rng(1).uniform(-0.2, 0.2, len(cluster)), X[:, g], "k.", markersize=2)
    ax.set_title(symbol[g])
finish("expression.png")

# Load a labelled atlas.
facts = read("data/atlas-cells.rds").listData
celltype = np.array(["" if t is None or t != t else str(t) for t in facts["celltype"]])
picked = r_sample(123, len(celltype), 2000)
kind = celltype[picked]
tab = pd.Series(kind[(kind != "") & (kind != "NA") & (kind != "<NA>")]).value_counts()
save(pd.DataFrame({"celltype": tab.index, "cells": tab.values}), "atlas.csv")
spots = read("data/atlas-maps.rds").listData["umap"]
spots = np.asarray(getattr(spots, "listData", spots)) if not isinstance(spots, pd.DataFrame) else spots.values
named = np.isin(kind, tab.index)
atlas_map = sc.AnnData(np.zeros((named.sum(), 1)), obs=pd.DataFrame({"celltype": pd.Categorical(kind[named])}), obsm={"X_umap": np.asarray(spots)[picked][named]})
sc.pl.umap(atlas_map, color="celltype", show=False)
finish("atlas.png")
atlas = lognorm(cells_by_genes("data/atlas-counts.rds")[picked])
used = np.isin(kind, tab.index[tab >= 10])
_, first = np.unique(symbol[: atlas.shape[1]], return_index=True)
shared = np.sort(first)
A, C, labels = atlas[used][:, shared].toarray(), X[:, shared], kind[used]
types = np.unique(labels)
print(A.shape)

# Name each cell after the most alike cells.
medians = np.array([np.median(A[labels == t], axis=0) for t in types])
wanted = round(500 * (2 / 3) ** np.log2(len(types)))
markers = {}
for a in range(len(types)):
    for b in range(len(types)):
        higher = medians[a] - medians[b]
        order = np.argsort(-higher, kind="stable")[:wanted]
        markers[a, b] = order[higher[order] > 0]


def similar(cell, among, which):
    """Each label's score: the 0.8 quantile of the rank correlations with its cells."""
    ranks = rankdata(np.vstack([C[cell][which][None], A[:, which][among]]), axis=1)
    ranks -= ranks.mean(axis=1, keepdims=True)
    ranks /= np.sqrt((ranks**2).sum(axis=1, keepdims=True))
    return ranks[1:] @ ranks[0]


everything = np.unique(np.concatenate(list(markers.values())))
unit = lambda m: (lambda r: r / np.sqrt((r**2).sum(axis=1, keepdims=True)))(rankdata(m, axis=1) - (m.shape[1] + 1) / 2)
like = unit(C[:, everything]) @ unit(A[:, everything]).T
scores = np.array([np.quantile(like[:, labels == t], 0.8, axis=1) for t in types]).T
label, margin = [], []
for cell in range(len(C)):
    rivals, s, before = np.arange(len(types)), scores[cell], 10**6
    while True:
        best = np.argmax(s)
        found, gap = rivals[best], s[best] - np.delete(s, best).max()
        rivals = rivals[s >= s[best] - 0.05]
        if len(rivals) == 1 or len(rivals) == before:
            break
        before = len(rivals)
        which = np.unique(np.concatenate([markers[a, b] for a in rivals for b in rivals]))
        among = np.isin(labels, types[rivals])
        r = similar(cell, among, which)
        s = np.array([np.quantile(r[labels[among] == types[t]], 0.8) for t in rivals])
    label.append(found)
    margin.append(gap)
label, margin = np.array(label), np.array(margin)
delta = scores[np.arange(len(C)), label] - np.median(scores, axis=1)
sure = types[label].astype(object)
for t in np.unique(label):
    d = delta[label == t]
    least = np.median(d) - 3 * 1.4826 * np.median(np.abs(d - np.median(d)))
    sure[(label == t) & (delta < least)] = None
save(pd.DataFrame({"cell": name, "label": types[label], "sure": sure, "margin": margin}).fillna("NA"), "labels.csv")
save(pd.DataFrame(scores, columns=types).assign(cell=name)[["cell", *types]], "scores.csv")
print((types[label] == known).sum(), "of 1000 cells have the label of the authors")


def heat(values, rows, columns, file):
    plt.figure(figsize=(10, 10))
    plt.imshow(values, aspect="auto", cmap="viridis", interpolation="nearest")
    plt.yticks(range(len(rows)), rows)
    if columns is not None:
        plt.xticks(range(len(columns)), columns, rotation=90)
    plt.colorbar()
    finish(file)


order = np.argsort(label, kind="stable")
low, high = scores.min(axis=1, keepdims=True), scores.max(axis=1, keepdims=True)
heat((((scores - low) / (high - low)) ** 3)[order].T, types, None, "scores.png")
for file, across in (("labels_clusters.png", cluster), ("labels_known.png", known)):
    t = pd.crosstab(sure[pd.notna(sure)], across[pd.notna(sure)])
    heat(np.log1p(t.values), t.index, t.columns, file)

# Name each cell by sets of genes.
_, _, auc, d = effects(A, labels)
sets, rows = {}, []
for i, t in enumerate(types):
    others = np.arange(len(types)) != i
    order = np.lexsort((-d[:, i, others].mean(axis=1), -np.median(auc[:, i, others], axis=1)))[:100]
    sets[t] = order
    typical = np.median(auc[order][:, i, others], axis=1)
    rows += [{"row": f"{t} {symbol[shared][g]}", "auc": v} for g, v in zip(order, typical)]
save(pd.DataFrame(rows), "sets.csv")
rng = np.random.default_rng(1)
raw = counts[:, shared].toarray()
order = np.array([np.lexsort((rng.random(raw.shape[1]), -row)) for row in raw])
rank = np.empty_like(order)
np.put_along_axis(rank, order, np.arange(1, raw.shape[1] + 1)[None, :], axis=1)
most = int(np.ceil(0.05 * raw.shape[1]))
area = {}
for t in types:
    r = np.sort(rank[:, sets[t]], axis=1)
    highest = sum(most - i for i in range(1, 101))
    area[t] = np.where(r < most, most - r, 0).sum(axis=1) / highest
area = pd.DataFrame(area)
save(area.assign(cell=name)[["cell", *types]], "auc.csv")
best = types[area.values.argmax(axis=1)]
save(pd.DataFrame({"cell": name, "label": best}), "set_labels.csv")
print((best == known).sum(), "of 1000 cells have the label of the authors")
for file, which in (("auc.png", types[:9]), ("auc_next.png", types[9:18])):
    fig, axes = plt.subplots(3, 3, figsize=(10, 10))
    for ax, t in zip(axes.ravel(), which):
        ax.hist(area[t], bins=60)
        ax.set_title(t)
    finish(file)
print("Erythroid2 and Erythroid3 share", len(set(sets["Erythroid2"]) & set(sets["Erythroid3"])), "of 100 genes")
