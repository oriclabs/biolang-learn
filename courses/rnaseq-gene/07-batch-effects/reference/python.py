# The rnaseqGene workflow's "Removing hidden batch effects" in Python: rdata reads the airway
# package's gse.rda, PyDESeq2 fits DESeq2's model and tests it, and numpy finds sva's surrogate
# variables and RUVSeq's factors of unwanted variation as those packages describe them. scipy's
# kernel density and smoothing spline stand in for R's density() and smooth.spline() in sva's
# local false discovery rates. PyDESeq2 takes no transcript lengths, so its normalized counts
# and p-values differ from DESeq2's, and so do the factors found from them.
import warnings

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy import stats
from scipy.interpolate import make_smoothing_spline

# The DESeqDataSet of the earlier lessons, fitted and tested.
with warnings.catch_warnings():
    # rdata has no Python class for Bioconductor's: it gives their parts as they are stored.
    warnings.simplefilter("ignore")
    gse = rdata.conversion.convert(rdata.parser.parse_file("data/gse.rda"))["gse"]
col_data = gse.colData.listData
samples = [str(s) for s in gse.colData.rownames]
genes_all = np.array([str(n) for n in gse.rowRanges.ranges.NAMES])
renamed = {"Untreated": "untrt", "Dexamethasone": "trt"}
info = pd.DataFrame({"cell": pd.Categorical(np.asarray(col_data["donor"]).astype(str)),
                     "dex": pd.Categorical([renamed[str(v)] for v in col_data["condition"]],
                                           categories=["untrt", "trt"])}, index=samples)
counts_all = np.rint(gse.assays.data.listData["counts"].values).astype(np.int64)
keep = (counts_all >= 10).sum(axis=1) >= 4
counts = pd.DataFrame(counts_all[keep].T, index=samples, columns=genes_all[keep])
inference = DefaultInference(n_cpus=1)
dds = DeseqDataSet(counts=counts, metadata=info, design="~ cell + dex", inference=inference, quiet=True)
dds.deseq2()
deseq_stats = DeseqStats(dds, contrast=["dex", "trt", "untrt"], inference=inference, quiet=True)
deseq_stats.summary()
res = deseq_stats.results_df.copy()


def turned(m):
    """A factor's sign means nothing: each column turned so the first sample's value is positive."""
    return m * np.where(m[0] < 0, -1.0, 1.0)


def residuals(y, x):
    """y (genes by samples) less its least-squares fit on the columns of x (samples by p)."""
    return y - y @ x @ np.linalg.solve(x.T @ x, x.T)


def f_pvalues(y, full, null):
    """sva's f.pvalue: the F test of the full design against the null one, gene by gene."""
    n = y.shape[1]
    rss1 = (residuals(y, full) ** 2).sum(axis=1)
    rss0 = (residuals(y, null) ** 2).sum(axis=1)
    df1, df0 = full.shape[1], null.shape[1]
    f = ((rss0 - rss1) / (df1 - df0)) / (rss1 / (n - df1))
    return stats.f.sf(f, df1 - df0, n - df1)


def local_fdr(p, lam=0.8, adjust=1.5, eps=1e-8):
    """sva's edge.lfdr: pi0 times the null density over the density of the probit p-values,
    smoothed by a spline, at most 1 and never falling as p grows."""
    pi0 = min(np.mean(p >= lam) / (1 - lam), 1.0)
    p = np.clip(p, eps, 1 - eps)
    x = stats.norm.ppf(p)
    iqr = np.subtract(*np.percentile(x, [75, 25]))
    bw = adjust * 0.9 * min(np.std(x, ddof=1), iqr / 1.34) * len(x) ** -0.2
    grid = np.linspace(x.min() - 3 * bw, x.max() + 3 * bw, 512)
    density = stats.gaussian_kde(x, bw_method=bw / np.std(x, ddof=1))(grid)
    smooth = make_smoothing_spline(grid, density)
    lfdr = np.minimum(pi0 * stats.norm.pdf(x) / smooth(x), 1.0)
    order = np.argsort(p, kind="stable")
    raised = np.empty_like(lfdr)
    raised[order] = np.maximum.accumulate(lfdr[order])
    return raised


def top_vectors(y, k):
    """The first k right singular vectors of y, samples by k."""
    return np.linalg.svd(y, full_matrices=False)[2][:k].T


def svaseq(dat, mod, mod0, n_sv, iterations=5):
    """sva's iteratively reweighted surrogate variables (irwsva.build) of log(counts + 1)."""
    y = np.log(dat + 1)
    sv = top_vectors(residuals(y, mod), n_sv)
    for _ in range(iterations):
        pprob_b = 1 - local_fdr(f_pvalues(y, np.hstack([mod, sv]), np.hstack([mod0, sv])))
        pprob_gam = 1 - local_fdr(f_pvalues(y, np.hstack([mod0, sv]), mod0))
        weighted = y * (pprob_gam * (1 - pprob_b))[:, None]
        sv = top_vectors(weighted - weighted.mean(axis=1, keepdims=True), n_sv)
    return turned(sv), pprob_gam, pprob_b


# Using SVA with DESeq2.
# The normalized counts of the genes whose mean is above 1; a full design with dex alone and a
# null design with the intercept alone, as if the cell lines were unknown.
normed = pd.DataFrame(dds.layers["normed_counts"], index=samples, columns=counts.columns).T
dat = normed[normed.mean(axis=1) > 1]
mod = np.column_stack([np.ones(len(samples)), (info["dex"] == "trt").astype(float)])
mod0 = np.ones((len(samples), 1))
sv, pprob_gam, pprob_b = svaseq(dat.to_numpy(), mod, mod0, n_sv=2)
factors = info.assign(sv1=sv[:, 0], sv2=sv[:, 1])
print(factors[["sv1", "sv2"]])
print(f"sva genes: {len(dat)}")
pd.DataFrame({"gene": dat.index, "weight_gam": pprob_gam, "weight_b": pprob_b}).to_csv(
    "sva_weights.csv", index=False)


def strips(columns, titles, file):
    """Each column as a strip chart over the cell lines, one above the other, with a line at 0."""
    fig, axes = plt.subplots(2, 1, figsize=(5, 5))
    cells = sorted(factors["cell"].unique())
    for ax, column, title in zip(axes, columns, titles):
        at = [cells.index(c) for c in factors["cell"]]
        ax.scatter(at, factors[column], marker="s", facecolors="none", edgecolors="black")
        ax.axhline(0, color="black", linewidth=0.8)
        ax.set_xticks(range(len(cells)), cells)
        ax.set_title(title)
    fig.tight_layout()
    fig.savefig(file)


# Plot the surrogate variables over the cell lines.
strips(["sv1", "sv2"], ["SV1", "SV2"], "sva.svg")

# Add the surrogate variables to the design.
print("design with SV: (Intercept) sv1 sv2 dextrt")

# Using RUV with DESeq2.
# The genes with a count above 5 in at least two samples, scaled by each sample's upper
# quartile as EDASeq's betweenLaneNormalization does, and as controls those whose p-value in
# the test of dex is above 0.1.
raw = counts.T
raw = raw[(raw > 5).sum(axis=1) >= 2]
upper = raw.quantile(0.75)
scaled = np.round(raw / (upper / upper.mean()))
not_sig = res.index[res["pvalue"] > 0.1]
empirical = [g for g in scaled.index if g in set(not_sig)]
# RUVg: the factors are the first left singular vectors of the control genes' centred log counts.
y = np.log(scaled.to_numpy().T + 1)
y = y - y.mean(axis=0)
w = turned(np.linalg.svd(y[:, scaled.index.get_indexer(empirical)], full_matrices=False)[0][:, :2])
factors = factors.assign(w1=w[:, 0], w2=w[:, 1])
print(factors[["w1", "w2"]])
print(f"ruv genes: {len(scaled)}, controls: {len(empirical)}")

# Plot the factors over the cell lines.
strips(["w1", "w2"], ["W1", "W2"], "ruv.svg")
factors.rename_axis("sample").reset_index()[["sample", "cell", "dex", "sv1", "sv2", "w1", "w2"]].to_csv(
    "factors.csv", index=False)

# Add the factors to the design.
print("design with W: (Intercept) w1 w2 dextrt")
