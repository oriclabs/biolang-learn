# The same steps with scanpy. Python has no emptyDrops in scanpy, so the test is written out here.
import numpy as np, pandas as pd, rdata, scanpy as sc, scipy.sparse as sp, matplotlib
from scipy.special import gammaln
from scipy.stats import false_discovery_control
from statsmodels.nonparametric.smoothers_lowess import lowess
matplotlib.use("Agg")
import matplotlib.pyplot as plt


class Object:
    def __init__(self, fields):
        self.__dict__.update(fields)


def plain(obj, attrs):
    return Object(attrs)


kinds = {k: plain for k in ("dgTMatrix", "dgCMatrix", "DataFrame", "DFrame")}


def read(path):
    return rdata.read_rds(path, constructor_dict={**rdata.conversion.DEFAULT_CLASS_MAP, **kinds})


def cells_by_genes(m):
    shape = tuple(int(n) for n in m.Dim)
    if hasattr(m, "j"):
        counts = sp.coo_matrix((m.x, (m.i, m.j)), shape=shape).T.tocsr()
    else:
        counts = sp.csc_matrix((m.x, m.i, m.p), shape=shape).T.tocsr()
    names = m.Dimnames[1]
    return counts, None if names is None else np.array([str(n) for n in names])


def save(table, file):
    table.to_csv(file, index=False)


def finish(file):
    plt.savefig(file, dpi=100, bbox_inches="tight")
    plt.close()


# Read every droplet.
genes = read("data/genes.rds").listData
ensembl, symbol = np.array(genes["ENSEMBL"]).astype(str), np.array(genes["SYMBOL"]).astype(str)
counts, barcodes = cells_by_genes(read("data/raw-5.rds"))
print(counts.shape)

# Rank the droplets.
total = np.asarray(counts.sum(axis=1)).ravel()
shown = np.sort(total)[::-1]
plt.loglog(np.arange(1, len(shown) + 1), shown, "k.")
plt.xlabel("rank")
plt.ylabel("Total UMI count")
finish("knee.png")

# Ask which droplets differ from the soup.
rng = np.random.default_rng(100)
soup = np.asarray(counts[total <= 100].sum(axis=0)).ravel()
seen = np.asarray(counts.sum(axis=0)).ravel() > 0
# Add-one smoothing where emptyDrops uses Good and Turing's.
share = (soup + 1) * seen / ((soup + 1) * seen).sum()
log_share = np.log(np.where(share > 0, share, 1))
tested = np.flatnonzero(total > 100)
knee = 24451.8  # DropletUtils' knee: every droplet above it is a cell


def chance(m, sums):
    logs = m.copy()
    logs.data = gammaln(m.data + 1)
    return gammaln(sums + 1) - np.asarray(logs.sum(axis=1)).ravel() + m @ log_share


observed = chance(counts[tested], total[tested])
sums = total[tested].astype(int)
genes_drawn, lower = np.flatnonzero(share), np.zeros(len(tested))
unsure = sums < knee
longest = sums[unsure].max()
rounds = 10000
for _ in range(rounds):
    draw = rng.choice(genes_drawn, size=longest, p=share[genes_drawn])
    # How often each drawn gene was drawn before: the chance grows count by count.
    by_gene = np.argsort(draw, kind="stable")
    starts = np.r_[0, np.flatnonzero(np.diff(draw[by_gene])) + 1]
    nth = np.empty(len(draw))
    nth[by_gene] = np.arange(len(draw)) - np.repeat(starts, np.diff(np.r_[starts, len(draw)])) + 1
    grown = np.cumsum(log_share[draw] + np.log(np.arange(1, len(draw) + 1)) - np.log(nth))
    lower[unsure] += grown[sums[unsure] - 1] <= observed[unsure]
p = (lower + 1) / (rounds + 1)
p[total[tested] >= knee] = 0
is_cell = tested[false_discovery_control(p) <= 0.001]
print(len(is_cell), "droplets hold a cell")

# Measure each cell.
adata = sc.AnnData(counts[is_cell].astype(float), obs=pd.DataFrame(index=barcodes[is_cell]), var=pd.DataFrame({"symbol": symbol}, index=ensembl))
adata.var["mito"] = adata.var["symbol"].str.startswith("mt-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mito"], percent_top=None, log1p=False, inplace=True)
qc = pd.DataFrame({"cell": adata.obs_names, "sum": adata.obs["total_counts"].values, "detected": adata.obs["n_genes_by_counts"].values, "mito": adata.obs["pct_counts_mito"].values / 100})
save(qc, "cells.csv")

# Set the limits.
spread = lambda v: 1.4826 * np.median(np.abs(v - np.median(v)))


def limits(mads):
    low = lambda v: np.exp(np.median(np.log(v)) - mads * spread(np.log(v)))
    return {"mads": f"{mads:g}", "sum": low(qc["sum"]), "detected": low(qc["detected"]), "mito": np.median(qc["mito"]) + mads * spread(qc["mito"])}


keeps = lambda t: ((qc["sum"] >= t["sum"]) & (qc["detected"] >= t["detected"]) & (qc["mito"] <= t["mito"])).values
found = [limits(3.0), limits(2.5)]
found = pd.DataFrame([{**t, "kept": int(keeps(t).sum())} for t in found])
print(found.to_string(index=False))
save(found, "limits.csv")
adata.obs["keep"] = pd.Categorical(keeps(limits(3.0)))
for measure, name in (("total_counts", "sum"), ("n_genes_by_counts", "detected"), ("pct_counts_mito", "mito")):
    sc.pl.violin(adata, measure, show=False)
    finish(f"qc_{name}.png")
sc.pl.scatter(adata, "total_counts", "pct_counts_mito", color="keep", show=False)
finish("qc_both.png")
adata = adata[adata.obs["keep"] == True].copy()
adata.layers["counts"] = adata.X.copy()

# Make the cells comparable.
size_factors = adata.obs["total_counts"] / adata.obs["total_counts"].mean()
plt.hist(np.log10(size_factors), bins=30)
plt.xlabel("log10(size factor)")
finish("size_factors.png")
sc.pp.normalize_total(adata, target_sum=adata.obs["total_counts"].mean())
sc.pp.log1p(adata, base=2)

# Find the genes that vary.
X = adata.X.tocsc()
mean = np.asarray(X.mean(axis=0)).ravel()
variance = (np.asarray(X.multiply(X).mean(axis=0)).ravel() - mean**2) * X.shape[0] / (X.shape[0] - 1)
fit = mean >= 0.1
curve = lowess(variance[fit] ** 0.25, mean[fit], frac=0.3, it=3, delta=0.01 * np.ptp(mean[fit]), return_sorted=True)
usual = np.where(fit, np.interp(mean, curve[:, 0], curve[:, 1]) ** 4, 0)
usual[~fit] = mean[~fit] / 0.1 * curve[0, 1] ** 4
residual = variance - usual
top = np.argsort(-residual)
plt.plot(mean, variance, "k.", markersize=1)
plt.plot(curve[:, 0], curve[:, 1] ** 4)
finish("variances.png")
varying = pd.DataFrame({"gene": ensembl, "symbol": symbol, "mean": mean, "variance": variance, "fitted": usual, "residual": residual}).iloc[top[:20]]
print(varying.head(6).to_string(index=False))
save(varying, "varying.csv")

# Reduce to 25 dimensions.
adata.var["highly_variable"] = np.isin(np.arange(len(ensembl)), top[:1000])
sc.pp.pca(adata, n_comps=25, random_state=100)
explained = pd.DataFrame({"PC": range(1, 26), "pct_var": 100 * adata.uns["pca"]["variance_ratio"]})
save(explained, "explained.csv")
print(f"the first 8 hold {explained.pct_var[:8].sum():.1f}% of the variance")
plt.stem(explained["PC"], explained["pct_var"])
plt.xlabel("PC")
plt.ylabel("Variance explained (%)")
finish("explained.png")
sc.pl.pca(adata, color="total_counts", show=False)
finish("pca_sum.png")
sc.pl.pca(adata, color="ENSMUSG00000055609", title="Hba-x", show=False)
finish("pca_hbax.png")
pd.plotting.scatter_matrix(pd.DataFrame(adata.obsm["X_pca"][:, :3], columns=["PC1", "PC2", "PC3"]), diagonal="kde", figsize=(7, 7))
finish("pca_three.png")

# Draw a map.
sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_pca", random_state=100)
sc.tl.tsne(adata, use_rep="X_pca", random_state=100)
sc.tl.umap(adata, min_dist=0.1, random_state=111)
sc.pl.tsne(adata, show=False)
finish("tsne.png")
sc.pl.tsne(adata, color="ENSMUSG00000025902", title="Sox17", show=False)
finish("tsne_sox17.png")
sc.pl.umap(adata, show=False)
finish("umap.png")

# Map the authors' cells the same way.
author = sc.AnnData(cells_by_genes(read("data/counts-5.rds"))[0].astype(float))
sc.pp.normalize_total(author, target_sum=np.asarray(author.X.sum(axis=1)).mean())
sc.pp.log1p(author, base=2)
sc.pp.highly_variable_genes(author, n_top_genes=4000)
sc.pp.pca(author, n_comps=25, random_state=100)
sc.pp.neighbors(author, n_neighbors=15, use_rep="X_pca", random_state=100)
sc.tl.umap(author, min_dist=0.1, random_state=111)
sc.pl.umap(author, show=False)
finish("umap_author.png")

# Look for doublets.
raw = sc.AnnData(adata.layers["counts"].copy(), obs=adata.obs[[]].copy())
sc.pp.scrublet(raw, random_state=100)
print("threshold", raw.uns["scrublet"].get("threshold"))
kind = np.where(raw.obs["predicted_doublet"], "doublet", "singlet")
adata.obs["class"] = kind
rows = [{"class": k, "cells": int((kind == k).sum()), "sum": adata.obs["total_counts"][kind == k].median(), "detected": adata.obs["n_genes_by_counts"][kind == k].median()} for k in ("singlet", "doublet")]
print(pd.DataFrame(rows).to_string(index=False))
save(pd.DataFrame(rows), "doublets.csv")
save(pd.DataFrame({"cell": adata.obs_names, "score": raw.obs["doublet_score"].values, "class": kind}), "doublet_cells.csv")
sc.pl.tsne(adata, color="class", show=False)
finish("tsne_doublets.png")
adata.obs["score"] = raw.obs["doublet_score"].values
for colour in ("score", "class"):
    sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color=colour, show=False)
    finish(f"doublet_{colour}.png")
