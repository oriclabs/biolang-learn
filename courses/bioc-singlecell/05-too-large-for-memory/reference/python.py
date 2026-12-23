# The same steps in Python: h5py reads the file in pieces, annoy searches fast, anndata exchanges the data.
import os
from concurrent.futures import ThreadPoolExecutor
import anndata, annoy, h5py, igraph, matplotlib, numpy as np, pandas as pd, random, rdata, scipy.sparse as sp
from scipy.sparse.linalg import svds
from sklearn.metrics import adjusted_rand_score
from sklearn.neighbors import NearestNeighbors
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


# Look into the file.
brain = h5py.File("data/brain-counts.h5")["counts"]
genes = read("data/brain-genes.rds")
print(brain, brain.dtype, os.path.getsize("data/brain-counts.h5") // 10**6, "MB on disk")

# Read it piece by piece.
mito = genes["Symbol"].astype(str).str.startswith("mt-").values


def measured(first):
    m = brain[first : first + 2000]
    total = m.sum(axis=1)
    return pd.DataFrame({"sum": total, "detected": (m > 0).sum(axis=1), "mito": m[:, mito].sum(axis=1) / total})


qc = pd.concat([measured(first) for first in range(0, 20000, 2000)], ignore_index=True)
qc.insert(0, "cell", np.arange(1, 20001))
print(len(qc), "cells,", round(qc["sum"].mean(), 1), "counts each")
save(qc, "brain.csv")

# Use every processor.
with ThreadPoolExecutor(2) as pool:
    print(list(pool.map(np.sqrt, [4, 9, 16, 25])))

# Find near neighbours fast.
facts = read("data/cells-5.rds").listData
counts = cells_by_genes("data/counts-5.rds")
logs = lognorm(counts)
X = logs.toarray()
mean, variance = X.mean(axis=0), X.var(axis=0, ddof=1)
fit = mean >= 0.1
curve = lowess(variance[fit] ** 0.25, mean[fit], frac=0.3, it=3, delta=0.01 * np.ptp(mean[fit]))
usual = np.where(fit, np.interp(mean, curve[:, 0], curve[:, 1]) ** 4, mean / 0.1 * curve[0, 1] ** 4)
residual = variance - usual
hvg = np.sort(np.argsort(-residual, kind="stable")[: min(4000, (residual > 0).sum())])
centred = X[:, hvg] - X[:, hvg].mean(axis=0)
u, s, _ = np.linalg.svd(centred, full_matrices=False)
points = u[:, :25] * s[:25]


def graph(near):
    """Cells joined by the neighbours they share, weighed by the ranks of those neighbours."""
    cells, k = len(near), near.shape[1] - 1
    rank = np.full((cells, cells), 10**6)
    np.put_along_axis(rank, near, np.arange(k + 1)[None, :], axis=1)
    edges, weights = [], []
    for a in range(cells):
        sums = (rank[a][near[a]] + rank[:, near[a]]).min(axis=1)
        for b in np.flatnonzero(sums[:a] < 10**6):
            edges.append((a, b))
            weights.append(max(k - sums[b] / 2, 1e-6))
    return igraph.Graph(cells, edges, edge_attrs={"weight": weights})


def numbered(found):
    order = {c: i + 1 for i, c in enumerate(dict.fromkeys(found))}
    return np.array([order[c] for c in found])


def numbered(found):
    order = {c: i + 1 for i, c in enumerate(dict.fromkeys(found))}
    return np.array([order[c] for c in found])


def with_self(near):
    return np.column_stack([np.arange(len(near)), near])


exact = NearestNeighbors(n_neighbors=10).fit(points).kneighbors(return_distance=False)
index = annoy.AnnoyIndex(25, "euclidean")
index.set_seed(1)
for i, p in enumerate(points):
    index.add_item(i, p)
index.build(50)
fast = np.array([[j for j in index.get_nns_by_item(i, 11) if j != i][:10] for i in range(len(points))])
kept = np.mean([len(set(a) & set(b)) / 10 for a, b in zip(exact, fast)])
random.seed(1)
groups = [numbered(graph(with_self(near)).community_multilevel(weights="weight").membership) for near in (exact, fast)]
print(pd.crosstab(groups[1], groups[0]))
ways = pd.DataFrame({"what": ["exact", "fast"], "clusters": [g.max() for g in groups], "neighbours": [1, kept], "agreement": [1, adjusted_rand_score(*groups)]})
print(ways.to_string(index=False))
save(ways, "neighbours.csv")

# Find components fast.
# The course takes the first 500 of the genes, in the order of the genome.
some = X[:, hvg[:500]] - X[:, hvg[:500]].mean(axis=0)
u, s, _ = np.linalg.svd(some, full_matrices=False)
v, q, _ = svds(some, k=5, random_state=1)
turned = lambda x: -x if x[0] < 0 else x
full, quick = turned(u[:, 0] * s[0]), turned(v[:, -1] * q[-1])
save(pd.DataFrame({"cell": np.arange(1, len(full) + 1), "exact": full, "fast": quick}), "component.csv")
print("largest difference", np.abs(full - quick).max())
plt.figure(figsize=(7, 7))
plt.plot(full, quick, "k.")
plt.axline((0, 0), slope=1, color="grey", linestyle="--")
plt.xlabel("exact")
plt.ylabel("fast")
finish("component.png")
plt.figure(figsize=(7, 7))
plt.hist(full - quick, bins=30)
plt.xlabel("diff")
finish("difference.png")

# Exchange the data with other programs.
example = anndata.read_h5ad("data/krumsiek11.h5ad")
print(example)
kinds = example.obs["cell_type"].value_counts()
save(pd.DataFrame({"cell_type": kinds.index, "cells": kinds.values}), "example.csv")
names = np.array(read("data/genes.rds").listData["ENSEMBL"]).astype(str)
cells = pd.DataFrame({"type": np.array(facts["celltype.mapped"]).astype(str)}, index=np.array(facts["cell"]).astype(str))
anndata.AnnData(counts, obs=cells, var=pd.DataFrame(index=names), layers={"logcounts": logs}).write_h5ad("sample-5.h5ad")
back = anndata.read_h5ad("sample-5.h5ad")
print("read back:", back.shape, "the same counts:", (back.X != counts).nnz == 0)
