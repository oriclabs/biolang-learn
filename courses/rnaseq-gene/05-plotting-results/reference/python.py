# The rnaseqGene workflow's "Plotting results" in Python: rdata reads the airway package's
# gse.rda, PyDESeq2 fits DESeq2's model, tests it and shrinks the fold changes with apeglm's
# prior, scipy clusters the genes, and matplotlib draws the plots. PyDESeq2 takes no
# transcript lengths, so its size factors are those of the counts alone. matplotlib has no
# beeswarm: the swarm is placed here as ggbeeswarm places it.
import warnings

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from matplotlib.colors import LinearSegmentedColormap
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.cluster.hierarchy import dendrogram, linkage


def save(fig, file):
    if file.endswith(".png"):
        fig.savefig(file, dpi=144)
    else:
        fig.savefig(file, format="svg")
    plt.close(fig)


def test(**options):
    stats = DeseqStats(dds, contrast=["dex", "trt", "untrt"], inference=inference, quiet=True, **options)
    stats.summary()
    return stats


# The DESeqDataSet of the earlier lessons, fitted, and its VST.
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
stats = test(alpha=0.1)
res = stats.results_df.copy()
lfc1 = test(alpha=0.1, lfc_null=1, alt_hypothesis="greaterAbs").results_df
dds.vst(use_design=True, fit_type="parametric")
vsd = pd.DataFrame(np.asarray(dds.layers["vst_counts"]).T, index=counts.columns, columns=samples)

# Plot the counts of one gene.
# Its counts divided by each sample's size factor, plus 0.5 so a count of 0 can sit on a log scale.
top_gene = res["padj"].idxmin()
print(f"top gene: {top_gene}")
gene_counts = pd.DataFrame({"sample": samples, "dex": info["dex"].astype(str), "cell": info["cell"].astype(str),
                            "count": np.asarray(dds.layers["normed_counts"])[:, counts.columns.get_loc(top_gene)] + 0.5})
gene_counts.to_csv("counts.csv", index=False)
place = {"untrt": 0, "trt": 1}
x = gene_counts["dex"].map(place).to_numpy()
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(x + np.random.default_rng(1).uniform(-0.05, 0.05, len(x)), gene_counts["count"],
           facecolors="none", edgecolors="black")
ax.set(yscale="log", xticks=[0, 1], xticklabels=list(place), xlim=(-0.5, 1.5), title=top_gene,
       xlabel="group", ylabel="normalized count")
save(fig, "counts.svg")


def swarm(x, y, cex=3):
    """Offsets of points from their x, as ggbeeswarm's swarm places them: from the lowest y
    up, each at the offset nearest its x that overlaps none placed before, the right first on
    a tie, the points' width and height cex hundredths of the groups and of the range of y."""
    xsize, ysize = 0.01 * cex * len(set(x)), 0.01 * cex * (y.max() - y.min())
    offsets = np.zeros(len(y))
    for group in set(x):
        placed = []
        for i in sorted(np.flatnonzero(x == group), key=lambda i: y[i]):
            near = [(px, (y[i] - py) / ysize) for px, py in placed if abs(y[i] - py) < ysize]
            candidates = [0.0] + [px + s * xsize * np.sqrt(1 - dy * dy) for px, dy in near for s in (1, -1)]
            free = [c for c in candidates if all(((c - px) / xsize) ** 2 + dy * dy >= 1 - 1e-9 for px, dy in near)]
            offsets[i] = min(free, key=abs)
            placed.append((offsets[i], y[i]))
    return offsets


cells = sorted(gene_counts["cell"].unique())
hues = dict(zip(cells, plt.get_cmap("tab10").colors))
fig, ax = plt.subplots(figsize=(4, 3))
shift = swarm(x, np.log10(gene_counts["count"].to_numpy()))
for cell in cells:
    rows = gene_counts["cell"] == cell
    ax.scatter((x + shift)[rows], gene_counts["count"][rows], color=hues[cell], label=cell)
ax.set(yscale="log", xticks=[0, 1], xticklabels=list(place), xlim=(-0.6, 1.6), xlabel="dex", ylabel="count")
ax.legend(title="cell", loc="center left", bbox_to_anchor=(1, 0.5))
fig.tight_layout()
save(fig, "counts_beeswarm.svg")
fig, ax = plt.subplots(figsize=(4, 3))
for cell in cells:
    rows = gene_counts[gene_counts["cell"] == cell].sort_values("dex", key=lambda d: d.map(place))
    ax.plot(rows["dex"].map(place), rows["count"], marker="o", markersize=6, color=hues[cell], label=cell)
ax.set(yscale="log", xticks=[0, 1], xticklabels=list(place), xlim=(-0.6, 1.6), xlabel="dex", ylabel="count")
ax.legend(title="cell", loc="center left", bbox_to_anchor=(1, 0.5))
fig.tight_layout()
save(fig, "counts_lines.svg")

# Shrink the fold changes, and draw the MA-plot.
# apeglm's Cauchy prior on the change with dexamethasone; the genes with padj < 0.1 in blue.
print(list(dds.varm["LFC"].columns))
unshrunk = res.copy()
stats.lfc_shrink(coeff="dex[T.trt]")
shrunken = stats.results_df
pd.DataFrame({"gene": shrunken.index, "base_mean": shrunken["baseMean"].to_numpy(),
              "log2fc": shrunken["log2FoldChange"].to_numpy(), "se": shrunken["lfcSE"].to_numpy(),
              "pvalue": shrunken["pvalue"].to_numpy(), "padj": shrunken["padj"].to_numpy()}).to_csv(
    "shrunken.csv", index=False)


def ma_plot(table, file, label=None):
    fig, ax = plt.subplots(figsize=(5, 5))
    change = table["log2FoldChange"].clip(-5, 5)
    colour = np.where(table["padj"] < 0.1, "blue", "#999999")
    inside = table["log2FoldChange"].abs() <= 5
    ax.scatter(table["baseMean"][inside], change[inside], s=4, c=colour[inside], linewidths=0)
    for edge, marker in ((5, "^"), (-5, "v")):
        beyond = (table["log2FoldChange"] > 5) if edge > 0 else (table["log2FoldChange"] < -5)
        ax.scatter(table["baseMean"][beyond], change[beyond], s=12, marker=marker, facecolors="none",
                   edgecolors=colour[beyond])
    ax.axhline(0, color="#666666", linewidth=3)
    if label is not None:
        g = table.loc[label]
        ax.scatter([g["baseMean"]], [g["log2FoldChange"]], s=120, facecolors="none", edgecolors="dodgerblue",
                   linewidths=1.5)
        ax.annotate(label, (g["baseMean"], g["log2FoldChange"]), xytext=(-8, 0), textcoords="offset points",
                    ha="right", va="center", color="dodgerblue")
    ax.set(xscale="log", ylim=(-5.4, 5.4), xlabel="mean of normalized counts", ylabel="log fold change")
    save(fig, file)


ma_plot(shrunken, "ma_shrunken.png")
ma_plot(unshrunk, "ma.png")

# Label one gene on the plot.
ma_plot(shrunken, "ma_labelled.png", label=shrunken["padj"].idxmin())

# Draw the histogram of p-values.
# Genes with a mean count above 1, so genes with almost no reads do not pile up at 1.
edges = np.arange(21) / 20
pvalues = shrunken["pvalue"][(shrunken["baseMean"] > 1) & shrunken["pvalue"].notna()]
fig, ax = plt.subplots(figsize=(5, 5))
heights, _, _ = ax.hist(pvalues, bins=edges, color="#7F7F7F", edgecolor="white")
ax.set(title="Histogram of p-values", xlabel="p-value", ylabel="Frequency")
save(fig, "pvalues.svg")
# numpy's bins are closed on the left, R's on the right: counted again as R counts them.
binned = pd.cut(pvalues, edges, include_lowest=True).value_counts(sort=False)
pd.DataFrame({"from": [f"{e:g}" for e in edges[:-1]], "to": [f"{e:g}" for e in edges[1:]],
              "genes": binned.to_numpy()}).to_csv("pvalues.csv", index=False)

# Cluster the most variable genes.
# The 20 genes whose VST values vary most across the samples, each shown as its difference from
# its own mean, clustered both ways, with the treatment and cell line above.
top = vsd.var(axis=1, ddof=1).sort_values(ascending=False).index[:20]
mat = vsd.loc[top].sub(vsd.loc[top].mean(axis=1), axis=0)
mat.rename_axis("gene").reset_index().to_csv("top_variable.csv", index=False)
rows = dendrogram(linkage(mat.to_numpy(), "complete"), no_plot=True)["leaves"]
columns = dendrogram(linkage(mat.to_numpy().T, "complete"), no_plot=True)["leaves"]
rdylbu = ["#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF", "#FEE090", "#FC8D59", "#D73027"]
fig = plt.figure(figsize=(5, 5))
tree_top = fig.add_axes([0.2, 0.82, 0.4, 0.13])
dendrogram(linkage(mat.to_numpy().T, "complete"), ax=tree_top, no_labels=True, color_threshold=0,
           above_threshold_color="black")
tree_top.axis("off")
tree_left = fig.add_axes([0.02, 0.2, 0.17, 0.55])
dendrogram(linkage(mat.to_numpy(), "complete"), ax=tree_left, orientation="left", no_labels=True,
           color_threshold=0, above_threshold_color="black")
tree_left.invert_yaxis()
tree_left.axis("off")
bars = fig.add_axes([0.2, 0.76, 0.4, 0.05])
levels = {"dex": ["untrt", "trt"], "cell": cells}
codes = np.array([[levels[name].index(info[name].iloc[j]) for j in columns] for name in ("dex", "cell")])
bars.imshow(np.where(np.arange(2)[:, None] == 0, codes, codes + 2), cmap=plt.get_cmap("tab10"), vmin=0, vmax=9,
            aspect="auto")
bars.set(xticks=[], yticks=[0, 1], yticklabels=["dex", "cell"])
bars.yaxis.tick_right()
body = fig.add_axes([0.2, 0.2, 0.4, 0.55])
shown = body.imshow(mat.to_numpy()[np.ix_(rows, columns)], aspect="auto",
                    cmap=LinearSegmentedColormap.from_list("rdylbu", rdylbu, N=100))
body.set_xticks(range(len(columns)), [samples[j] for j in columns], rotation=90, fontsize=7)
body.set_yticks(range(len(rows)), [mat.index[i] for i in rows], fontsize=6)
body.yaxis.tick_right()
fig.colorbar(shown, cax=fig.add_axes([0.88, 0.45, 0.03, 0.3]))
save(fig, "genes_heatmap.svg")

# See why low counts are filtered.
# The genes in seven bins of mean count, and in each the fraction with p < 0.05 in the test of a
# change larger than 2 times: genes with few reads almost never reach it.
qs = np.concatenate([[0], np.quantile(lfc1["baseMean"][lfc1["baseMean"] > 0], np.arange(7) / 6)])
bins = pd.cut(lfc1["baseMean"], qs)
middles = (qs[1:] + qs[:-1]) / 2
names = [f"~{float(f'{m:.2g}'):.0f}" for m in middles]
fraction = (lfc1["pvalue"] < 0.05).where(lfc1["pvalue"].notna()).groupby(bins, observed=False).mean()
filtering = pd.DataFrame({"bin": names, "fraction": fraction.to_numpy()})
filtering.to_csv("filtering.csv", index=False)
for b, f in zip(names, fraction):
    print(f"  {b} {f:.6f}")
fig, ax = plt.subplots(figsize=(6, 5))
ax.bar(names, fraction, color="#BEBEBE", edgecolor="black")
ax.set(xlabel="mean normalized count", ylabel="fraction of small p values")
save(fig, "filtering.svg")
print("saved counts.csv, shrunken.csv, pvalues.csv, top_variable.csv and filtering.csv")
