# The same steps in Python, with the tools Python has for them: Harmony brings the samples together and
# PyDESeq2 tests the genes. The random cells, the filter and the sizes of the samples are those of R, written out.
import warnings
import harmonypy, matplotlib, numpy as np, pandas as pd, rdata, scanpy as sc, scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.cluster.hierarchy import linkage, leaves_list
from sklearn.neighbors import NearestNeighbors
from statsmodels.nonparametric.smoothers_lowess import lowess
matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")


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


def r_samples(seed, draws):
    """What R draws with set.seed(seed) and one sample(count, wanted) after the other."""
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
    for count, wanted in draws:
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
        yield np.array(out)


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


# Load six samples.
numbers = [5, 6, 7, 8, 9, 10]
genes = np.array(read("data/genes.rds").listData["ENSEMBL"]).astype(str)
facts = [read(f"data/cells-{s}.rds").listData for s in numbers]
facts = [pd.DataFrame({"cell": f["cell"], "sample": s, "type": np.array(f["celltype.mapped"]).astype(str)}) for s, f in zip(numbers, facts)]
facts = [f[f.type != "Doublet"] for f in facts]
draws = r_samples(29482, [(len(f), round(len(f) / 2)) for f in facts])
cells, counts = [], []
for s, f, drawn in zip(numbers, facts, draws):
    cells.append(f.iloc[drawn])
    counts.append(cells_by_genes(f"data/counts-{s}.rds")[f.index[drawn]])
cells, counts = pd.concat(cells, ignore_index=True), sp.vstack(counts).tocsr()
print(counts.shape)
save(cells, "cells.csv")

# See the samples lie apart.
logs = lognorm(counts)
mean = np.asarray(logs.mean(axis=0)).ravel()
n = logs.shape[0]
variance = (np.asarray(logs.multiply(logs).mean(axis=0)).ravel() - mean**2) * n / (n - 1)
fit = mean >= 0.1
curve = lowess(variance[fit] ** 0.25, mean[fit], frac=0.3, it=3, delta=0.01 * np.ptp(mean[fit]))
usual = np.where(fit, np.interp(mean, curve[:, 0], curve[:, 1]) ** 4, mean / 0.1 * curve[0, 1] ** 4)
residual = variance - usual
hvg = np.sort(np.argsort(-residual, kind="stable")[: min(4000, (residual > 0).sum())])
adata = sc.AnnData(logs[:, hvg].toarray(), obs=cells.set_index("cell").assign(sample=lambda t: pd.Categorical(t["sample"].astype(str), [str(s) for s in numbers])))
sc.pp.pca(adata, n_comps=25)


def maps(points, state):
    adata.obsm["use"] = points
    sc.tl.tsne(adata, use_rep="use", random_state=1, n_jobs=6)
    for by, name in (("sample", "samples"), ("type", "types")):
        sc.pl.tsne(adata, color=by, show=False)
        finish(f"{name}_{state}.png")


maps(adata.obsm["X_pca"], "before")

# Bring the samples together.
met = np.asarray(harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, "sample", verbose=False).Z_corr)
merged = met if len(met) == n else met.T
maps(merged, "after")


def of_own(points):
    near = NearestNeighbors(n_neighbors=15).fit(points).kneighbors(return_distance=False)
    own = cells["sample"].values
    return (own[near] == own[:, None]).mean()


mixing = pd.DataFrame({"state": ["before", "after"], "own_sample": [of_own(adata.obsm["X_pca"]), of_own(merged)]})
print(mixing.to_string(index=False))
save(mixing, "mixing.csv")


# Add up the cells of each type in each sample.
def of_type(kind):
    rows = [np.asarray(counts[((cells["type"] == kind) & (cells["sample"] == s)).values].sum(axis=0)).ravel() for s in numbers]
    return pd.DataFrame(np.array(rows).T, index=genes, columns=[str(s) for s in numbers])


# Test the genes of one cell type.
def expressed(y):
    """edgeR's filterByExpr for three samples on each side."""
    size = y.sum().values
    enough = 10 / np.median(size) * 1e6
    return ((y / size * 1e6 >= enough).sum(axis=1) >= 3) & (y.sum(axis=1) >= 15 - 1e-14)


def tmm(y, size):
    """The trimmed mean of M values: the factors of edgeR's normLibSizes."""
    y = y.values[(y.values > 0).any(axis=1)].astype(float)
    upper = np.quantile(y, 0.75, axis=0) / size
    ref = np.argmin(np.abs(upper - upper.mean()))
    out = []
    for j in range(y.shape[1]):
        a, b = y[:, j], y[:, ref]
        ok = (a > 0) & (b > 0)
        p, q = a[ok] / size[j], b[ok] / size[ref]
        m, e = np.log2(p / q), (np.log2(p) + np.log2(q)) / 2
        v = (size[j] - a[ok]) / size[j] / a[ok] + (size[ref] - b[ok]) / size[ref] / b[ok]
        if np.abs(m).max() < 1e-6:
            out.append(1.0)
            continue
        count = len(m)
        low, less = int(count * 0.3) + 1, int(count * 0.05) + 1
        rank = lambda x: pd.Series(x).rank().values
        keep = (rank(m) >= low) & (rank(m) <= count + 1 - low) & (rank(e) >= less) & (rank(e) <= count + 1 - less)
        out.append(2 ** ((m[keep] / v[keep]).sum() / (1 / v[keep]).sum()))
    out = np.array(out)
    return out / np.exp(np.log(out).mean())


facts = pd.DataFrame({"pool": ["a3", "a3", "a4", "a4", "a5", "a5"], "tomato": ["yes", "no"] * 3}, index=[str(s) for s in numbers])


def tested(y, design, sizes=None, beyond=0):
    dds = DeseqDataSet(counts=y.T.astype(int), metadata=facts, design=design, refit_cooks=False, quiet=True)
    if sizes is None:
        dds.deseq2()
    else:
        dds.obs["size_factors"] = sizes / np.exp(np.log(sizes).mean())
        for step in (dds.fit_genewise_dispersions, dds.fit_dispersion_trend, dds.fit_dispersion_prior, dds.fit_MAP_dispersions, dds.fit_LFC, dds.calculate_cooks):
            step()
    stats = DeseqStats(dds, contrast=["tomato", "yes", "no"], quiet=True, independent_filter=False, cooks_filter=False,
                       lfc_null=beyond, alt_hypothesis="greaterAbs" if beyond else None)
    stats.summary()
    t = stats.results_df.sort_values("pvalue", kind="stable")
    return dds, pd.DataFrame({"row": t.index, "logFC": t.log2FoldChange, "p": t.pvalue, "padj": t.padj})


whole = of_type("Mesenchyme")
size = whole.sum().values.astype(float)
y = whole[expressed(whole)]
print(len(y), "genes are tested")
factor = tmm(y, size)
save(pd.DataFrame({"sample": numbers, "cells": [((cells["type"] == "Mesenchyme") & (cells["sample"] == s)).sum() for s in numbers], "total": size, "factor": factor}), "mesenchyme_samples.csv")
real = size * factor
prior = 2 * real / real.mean()
cpm = np.log2((y.values + prior) / (real + 2 * prior) * 1e6)
fig, axes = plt.subplots(2, 3, figsize=(10, 7))
for j, ax in enumerate(axes.ravel()):
    rest = np.delete(cpm, j, axis=1).mean(axis=1)
    ax.plot((cpm[:, j] + rest) / 2, cpm[:, j] - rest, "k.", markersize=2)
    ax.axhline(0, color="grey")
    ax.set_title(numbers[j])
fig.tight_layout()
finish("md.png")
far = np.array([[np.sort((cpm[:, a] - cpm[:, b]) ** 2)[-500:].mean() for b in range(6)] for a in range(6)])
centre = np.eye(6) - 1 / 6
values, vectors = np.linalg.eigh(-centre @ far @ centre / 2)
share = values / values[values > 0].sum() * 100
plt.figure(figsize=(7, 7))
for i, s in enumerate(numbers):
    x, up = vectors[i, -1] * values[-1] ** 0.5, vectors[i, -2] * values[-2] ** 0.5
    plt.plot(x, up, ".", alpha=0)
    plt.text(x, up, str(s), color="blue" if i % 2 else "red")
plt.xlabel(f"Leading logFC dim 1 ({share[-1]:.0f}%)")
plt.ylabel(f"Leading logFC dim 2 ({share[-2]:.0f}%)")
finish("mds.png")
dds, found = tested(y, "~pool + tomato")
print(found.head(6).to_string(index=False))
print((found.padj < 0.05).sum(), "genes change")
save(found, "mesenchyme.csv")
average, order = cpm.mean(axis=1), np.argsort(cpm.mean(axis=1))
column = lambda name: np.sqrt(np.asarray(dds.var[name], dtype=float))
for file, points, label in (("bcv.png", "dispersions", "Coefficient of variation"), ("ql.png", "genewise_dispersions", "Before and after the draw to the trend")):
    plt.figure(figsize=(7, 7))
    plt.plot(average, column(points), "k.", markersize=2)
    if file == "ql.png":
        plt.plot(average, column("dispersions"), "r.", markersize=2)
        plt.ylim(0, 1)
    plt.plot(average[order], column("fitted_dispersions")[order], "b-", linewidth=0.5)
    plt.xlabel("Average log CPM")
    plt.ylabel(label)
    finish(file)

# Compare two designs.
whole = of_type("Erythroid3")
y = whole[expressed(whole)]
for file, design in (("erythroid_pool.csv", "~pool + tomato"), ("erythroid_plain.csv", "~tomato")):
    found = tested(y, design)[1]
    print(file, (found.padj < 0.05).sum(), "genes change")
    save(found, file)

# Compare the number of cells.
table = pd.crosstab(cells["type"], cells["sample"])
table = table[table.sum(axis=1) >= 10]
table.columns = [str(c) for c in table.columns]
save(table.set_axis([f"s{c}" for c in table.columns], axis=1).rename_axis("type").reset_index(), "abundance.csv")
total = table.sum().values.astype(float)
for file, sizes, beyond in (("types_normalised.csv", total * tmm(table, total), 0), ("types_beyond_two.csv", total, 1)):
    found = tested(table, "~pool + tomato", sizes, beyond)[1]
    print(found.head(4).to_string(index=False))
    save(found, file)
down, across = leaves_list(linkage(table.values, "complete")), leaves_list(linkage(table.values.T, "complete"))
plt.figure(figsize=(7, 7))
plt.imshow(table.values[down][:, across], aspect="auto", cmap="RdYlBu_r")
plt.yticks(range(len(down)), table.index[down])
plt.xticks(range(6), table.columns[across])
plt.colorbar()
finish("abundance.png")
