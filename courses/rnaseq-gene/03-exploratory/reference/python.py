# The rnaseqGene workflow's "Exploratory analysis and visualization" in Python: rdata reads
# the airway package's gse.rda, PyDESeq2 gives the variance stabilizing transformation,
# glmpca the generalized PCA, scipy and scikit-learn the distances, clusters and principal
# components, and matplotlib the plots. No Python package has DESeq2's rlog or PoiClaClu's
# Poisson distance: the rlog is left out, and the Poisson distance is written here from
# Witten's paper (Annals of Applied Statistics 2011, 5(4):2493-2518).
import warnings

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from glmpca.glmpca import glmpca
from matplotlib.colors import LinearSegmentedColormap
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

HUES = {"untrt": "#F8766D", "trt": "#00BFC4"}
MARKERS = {"N052611": "o", "N061011": "^", "N080611": "s", "N61311": "+"}


def save(fig, file):
    fig.savefig(file, format="svg")
    plt.close(fig)


# The DESeqDataSet of the last lesson.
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
info.index.name = "sample"
# np.rint rounds an exact half to even, as R does.
counts_all = np.rint(gse.assays.data.listData["counts"].values).astype(np.int64)

# Pre-filter the dataset.
print(f"genes before: {len(counts_all)}")
smallest_group_size = 4
keep = (counts_all >= 10).sum(axis=1) >= smallest_group_size
counts = counts_all[keep]
genes = genes_all[keep]
print(f"genes kept: {len(counts)}")


# See how the spread of counts grows with their mean.
# As vsn's meanSdPlot: each row's standard deviation against its mean, in hexagons, and the
# running median in red.
def mean_sd(rows, file):
    mean = rows.mean(axis=1)
    sd = rows.std(axis=1, ddof=1)
    ranked = sd[np.argsort(mean, kind="stable")]
    n = len(mean)
    rank = np.arange(1, n + 1) / n
    mids = np.arange(1, 40) * 0.025
    line = [np.median(ranked[np.abs(rank - m) <= 0.05]) for m in mids]
    fig, ax = plt.subplots(figsize=(6, 4.5))
    cells = ax.hexbin(mean, sd, gridsize=50, bins="log", cmap="Blues_r", mincnt=1)
    ax.plot(np.quantile(mean, mids), line, color="red")
    fig.colorbar(cells, ax=ax, label="count")
    ax.set_xlabel("mean")
    ax.set_ylabel("sd")
    save(fig, file)


rng = np.random.default_rng(1)
lam = 10 ** np.linspace(-1, 2, 1000)
cts = rng.poisson(lam[:, None], size=(1000, 100)).astype(float)
mean_sd(cts, "mean_sd_poisson.svg")
mean_sd(np.log2(cts + 1), "mean_sd_log.svg")

# Transform the counts.
# PyDESeq2's VST with the design (DESeq2's blind = FALSE). It has neither DESeq2's transcript
# length factors nor its fit to 1000 genes, so its levels differ a little from DESeq2's.
whole = pd.DataFrame(counts.T, index=samples, columns=genes)
dds = DeseqDataSet(counts=whole, metadata=info, design="~ cell + dex",
                   inference=DefaultInference(n_cpus=1), quiet=True)
dds.vst(use_design=True, fit_type="parametric")
vsd = np.asarray(dds.layers["vst_counts"]).T
print("vst")
for i in range(3):
    print(f"  {genes[i]} " + " ".join(f"{x:.6f}" for x in vsd[i]))
print("rlog: not in PyDESeq2")
vst_table = pd.DataFrame(vsd, index=pd.Index(genes, name="gene"), columns=samples)
vst_table.reset_index().to_csv("vst.csv", index=False)

# Compare two samples after each transformation.
# log2 of normalized counts plus 1 against the VST; PyDESeq2 has no rlog to draw beside them.
sizes = dds.obs["size_factors"].to_numpy()
fig, axes = plt.subplots(1, 2, figsize=(6, 3), sharex=True, sharey=True)
for ax, (name, values) in zip(axes, [("log2(x + 1)", np.log2(counts / sizes + 1)), ("vst", vsd)]):
    ax.hexbin(values[:, 0], values[:, 1], gridsize=80, bins="log", cmap="Blues_r", mincnt=1)
    ax.set_title(name)
    ax.set_aspect("equal")
    ax.set_xlabel("x")
axes[0].set_ylabel("y")
fig.tight_layout()
save(fig, "transform.svg")

# Measure the distances between samples.
# Euclidean distances between the samples' VST levels, clustered with complete linkage as
# pheatmap does, darker for closer.
labels = [f"{d} - {c}" for d, c in zip(info["dex"], info["cell"])]
blues = ["#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C", "#08306B"]
colours = LinearSegmentedColormap.from_list("blues", blues[::-1], N=255)


def heat(apart, file):
    tree = linkage(squareform(apart, checks=False), "complete")
    fig = plt.figure(figsize=(6.1, 4.5))
    top = fig.add_axes([0.16, 0.8, 0.5, 0.15])
    order = dendrogram(tree, ax=top, no_labels=True, color_threshold=0, above_threshold_color="black")["leaves"]
    top.axis("off")
    left = fig.add_axes([0.02, 0.05, 0.14, 0.75])
    dendrogram(tree, ax=left, orientation="left", no_labels=True, color_threshold=0, above_threshold_color="black")
    left.invert_yaxis()
    left.axis("off")
    body = fig.add_axes([0.16, 0.05, 0.5, 0.75])
    shown = body.imshow(apart[np.ix_(order, order)], cmap=colours, aspect="auto")
    body.set_xticks([])
    body.set_yticks(range(len(order)), [labels[i] for i in order], fontsize=8)
    body.yaxis.tick_right()
    fig.colorbar(shown, cax=fig.add_axes([0.88, 0.5, 0.03, 0.3]))
    save(fig, file)


def square(apart):
    table = pd.DataFrame(apart, index=pd.Index(samples, name="sample"), columns=samples)
    return table.reset_index()


apart = squareform(pdist(vsd.T))
heat(apart, "distances.svg")
square(apart).to_csv("distances.csv", index=False)
masked = apart + np.diag(np.full(len(samples), np.inf))
print("nearest by VST distance: " + " ".join(f"{s}>{samples[j]}" for s, j in zip(samples, masked.argmin(axis=1))))


# Measure the Poisson distances.
# Witten's distance: the counts raised to the power alpha under which they fit a Poisson model
# best, chosen from 50 values between 0.01 and 1, then for each pair of samples the deviance of
# a model in which they differ against one in which they do not.
def poisson_distance(x, beta=1.0):
    """x: samples by genes."""
    n, p = x.shape

    def statistic(alpha):
        y = x ** alpha
        expected = np.outer(y.sum(axis=1), y.sum(axis=0)) / y.sum()
        kept = expected > 0
        return ((y - expected) ** 2 / np.where(kept, expected, 1))[kept].sum()

    grid = np.linspace(0.01, 1, 50)
    alpha = grid[np.argmin([abs(statistic(a) - (n - 1) * (p - 1)) for a in grid])]
    y = x ** alpha
    distances = np.zeros((n, n))
    for i in range(n):
        for k in range(i + 1, n):
            two = y[[i, k]]
            size = two.sum(axis=1) / two.sum()
            expected = np.outer(size, two.sum(axis=0))
            ratio = (two + beta) / (expected + beta)
            d = (expected - expected * ratio + np.where(two > 0, two * np.log(ratio), 0)).sum()
            distances[i, k] = distances[k, i] = d
    return distances, alpha


poisd, alpha = poisson_distance(counts.T.astype(float))
print(f"Poisson distances on counts to the power {alpha:.4f}")
heat(poisd, "poisson_distances.svg")
square(poisd).to_csv("poisson_distances.csv", index=False)


def points_plot(x, y, xlabel, ylabel, title, file, colour_by=None):
    fig, ax = plt.subplots(figsize=(6, 4.5))
    for i, s in enumerate(samples):
        dex, cell = info.loc[s, "dex"], info.loc[s, "cell"]
        if colour_by is None:
            ax.scatter(x[i], y[i], s=40, color=HUES[dex], marker=MARKERS[cell])
        else:
            ax.scatter(x[i], y[i], s=40, color=colour_by[i][1], label=colour_by[i][0])
    if colour_by is None:
        handles = [plt.Line2D([], [], color=HUES[d], marker="o", linestyle="") for d in HUES]
        handles += [plt.Line2D([], [], color="black", marker=m, linestyle="") for m in MARKERS.values()]
        ax.legend(handles, list(HUES) + list(MARKERS), loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    else:
        ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False, title="group")
    ax.set_aspect("equal")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title, loc="left")
    ax.grid(color="#EBEBEB")
    ax.set_axisbelow(True)
    for side in ax.spines.values():
        side.set_visible(False)
    fig.tight_layout()
    save(fig, file)


first = samples.index("SRR1039508")

# Draw the PCA plot.
# As DESeq2's plotPCA: the 500 genes whose VST levels vary most, centred; each component turned
# so that SRR1039508 lies on the negative side, as R has it.
top = vsd[np.argsort(-vsd.var(axis=1, ddof=1), kind="stable")[:500]]
model = PCA().fit(top.T)
scores = model.transform(top.T)[:, :2]
scores = scores * np.where(scores[first] > 0, -1.0, 1.0)
share = model.explained_variance_ratio_
print(f"PC1 {share[0] * 100:.1f}% PC2 {share[1] * 100:.1f}% of the variance")
xlabel, ylabel = f"PC1: {round(share[0] * 100)}% variance", f"PC2: {round(share[1] * 100)}% variance"
group = [f"{d}:{c}" for d, c in zip(info["dex"], info["cell"])]
levels = sorted(set(group))
hues = plt.get_cmap("hsv")(np.linspace(0, 1, len(levels) + 1))[:-1]
points_plot(scores[:, 0], scores[:, 1], xlabel, ylabel, None, "pca_groups.svg",
            colour_by=[(g, hues[levels.index(g)]) for g in group])
points_plot(scores[:, 0], scores[:, 1], xlabel, ylabel, "PCA with VST data", "pca.svg")

# Draw the generalized PCA plot.
# glmpca with Poisson counts, no penalty, run until it converges, then put on its principal
# axes, each turned so its loadings sum to more than 0.
np.random.seed(1)
fit = glmpca(counts.astype(float), 2, fam="poi", ctl={"maxIter": 3000, "eps": 1e-12}, penalty=0)
print(f"GLM-PCA deviance {fit['dev'][-1]:.1f}")
u, d, vt = np.linalg.svd(fit["factors"] @ fit["loadings"].T, full_matrices=False)
turn = np.sign(vt[:2].sum(axis=1))
factors = u[:, :2] * d[:2] * turn
points_plot(factors[:, 0], factors[:, 1], "dim1", "dim2", "glmpca - Generalized PCA", "glmpca.svg")


# Draw the MDS plots.
# Classical multidimensional scaling as R's cmdscale: the doubly centred squared distances,
# their two largest eigenvectors scaled by the square roots of the eigenvalues. Axis 1 is
# turned so SRR1039508 is negative, axis 2 so it is positive, as R has them.
def mds(apart):
    n = len(apart)
    centre = np.eye(n) - 1 / n
    b = -0.5 * centre @ (apart ** 2) @ centre
    values, vectors = np.linalg.eigh(b)
    top = np.argsort(values)[::-1][:2]
    pts = vectors[:, top] * np.sqrt(values[top])
    return pts * np.array([-1.0 if pts[first, 0] > 0 else 1.0, -1.0 if pts[first, 1] < 0 else 1.0])


mds_vst = mds(apart)
mds_pois = mds(poisd)
points_plot(mds_vst[:, 0], mds_vst[:, 1], "1", "2", "MDS with VST data", "mds_vst.svg")
points_plot(mds_pois[:, 0], mds_pois[:, 1], "1", "2", "MDS with PoissonDistances", "mds_poisson.svg")

pd.DataFrame({"sample": samples, "dex": info["dex"].astype(str).to_numpy(), "cell": info["cell"].astype(str).to_numpy(),
              "PC1": scores[:, 0], "PC2": scores[:, 1],
              "glm_dim1": factors[:, 0], "glm_dim2": factors[:, 1],
              "mds_vst_1": mds_vst[:, 0], "mds_vst_2": mds_vst[:, 1],
              "mds_poisson_1": mds_pois[:, 0], "mds_poisson_2": mds_pois[:, 1]}).to_csv("samples.csv", index=False)
print("saved vst.csv, distances.csv, poisson_distances.csv, samples.csv and the plots")
