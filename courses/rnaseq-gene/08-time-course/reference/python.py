# The rnaseqGene workflow's "Time course experiments" in Python: rdata reads the fission
# package's fission.RData, PyDESeq2 fits DESeq2's model with the strain:minute interaction and
# makes its likelihood ratio and Wald tests, scipy clusters the genes, and matplotlib draws
# the plots.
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
    fig.savefig(file, format="svg")
    plt.close(fig)


# Load the time course.
# The fission package's counts, 7039 genes in 36 samples, with each sample's strain and minute.
class Lenient(rdata.conversion.SimpleConverter):
    """rdata's converter, reading R functions and unevaluated promises as None: the
    environment that holds the counts also reaches R code rdata cannot convert, and nothing
    here needs it."""

    def _convert_next(self, obj):
        kind = getattr(getattr(obj, "info", None), "type", None)
        if kind in (rdata.parser.RObjectType.PROM, rdata.parser.RObjectType.CLO):
            return None
        return super()._convert_next(obj)


with warnings.catch_warnings():
    # rdata has no Python class for Bioconductor's: it gives their parts as they are stored.
    warnings.simplefilter("ignore")
    fission = Lenient().convert(rdata.parser.parse_file("data/fission.RData"))["fission"]
col_data = fission.colData.listData
# The assays are a reference class: its field data is kept in its environment as ".->data".
counts_matrix = vars(fission.assays)[".xData"].maps[0][".->data"].listData["counts"]
samples = [str(s) for s in counts_matrix.coords[counts_matrix.dims[1]].values]
genes = np.array([str(g) for g in counts_matrix.coords[counts_matrix.dims[0]].values])
symbols = np.array([str(s) for s in fission.rowRanges.elementMetadata.listData["symbol"]])
minutes = [0, 15, 30, 60, 120, 180]
# The minutes are categories, ordered as numbers: 0 first, as the reference, then 15 to 180.
info = pd.DataFrame({"strain": pd.Categorical(np.asarray(col_data["strain"]).astype(str), categories=["wt", "mut"]),
                     "minute": pd.Categorical(np.asarray(col_data["minute"]).astype(str),
                                              categories=[str(m) for m in minutes])}, index=samples)
counts = pd.DataFrame(np.asarray(counts_matrix.values).T.astype(np.int64), index=samples, columns=genes)
print(f"genes: {len(genes)} samples: {len(samples)}")

# Test for a strain-specific change over time.
# A likelihood ratio test of the full design against one without the strain:minute terms: a
# small p-value means the strains differ at one or more time points after time 0, beyond
# their difference at time 0. A gene that rises the same way in both strains is not found.
inference = DefaultInference(n_cpus=1)
dds = DeseqDataSet(counts=counts, metadata=info, design="~ strain + minute + strain:minute",
                   inference=inference, quiet=True)
dds.deseq2()
names = list(dds.obsm["design_matrix"].columns)
last = np.zeros(len(names))
last[-1] = 1
lrt = DeseqStats(dds, contrast=last, reduced="~ strain + minute", alpha=0.1, inference=inference, quiet=True)
lrt.summary()
time_course = pd.DataFrame({"gene": genes, "symbol": symbols, "base_mean": lrt.results_df["baseMean"].to_numpy(),
                            "stat": lrt.results_df["stat"].to_numpy(), "pvalue": lrt.results_df["pvalue"].to_numpy(),
                            "padj": lrt.results_df["padj"].to_numpy()})
ranked = time_course.dropna(subset=["padj"]).sort_values("padj", kind="stable")
print(ranked.head(4).to_string(index=False))
print(f"strain-specific over time: {(ranked['padj'] < 0.1).sum()}")
time_course.to_csv("time_course.csv", index=False)

# Plot the counts of the top gene over time.
# Its counts divided by each sample's size factor, plus 0.5 as plotCounts adds, against the
# minute, one colour for each strain, and a line through each strain's mean at each minute. On
# the log scale ggplot averages the logs, so the line joins geometric means.
top_gene = ranked["gene"].iloc[0]
print(f"top gene: {top_gene}")
top_counts = pd.DataFrame({"sample": samples, "minute": info["minute"].astype(int).to_numpy(),
                           "strain": info["strain"].astype(str).to_numpy(),
                           "count": counts[top_gene].to_numpy() / dds.obs["size_factors"].to_numpy() + 0.5})
fig, ax = plt.subplots(figsize=(6, 4.5))
for strain in ["wt", "mut"]:
    rows = top_counts[top_counts["strain"] == strain]
    means = rows.groupby("minute")["count"].apply(lambda c: 10 ** np.log10(c).mean())
    shown = ax.scatter(rows["minute"], rows["count"], label=strain)
    ax.plot(means.index, means.to_numpy(), color=shown.get_facecolor()[0])
ax.set(yscale="log", xlabel="minute", ylabel="count")
ax.legend(title="strain", loc="center left", bbox_to_anchor=(1, 0.5))
fig.tight_layout()
save(fig, "fission_counts.svg")
top_counts.to_csv("top_gene_counts.csv", index=False)

# Test one time point.
# The coefficients of the design, then a Wald test of one of them: how much more (or less) the
# mutant's level changed from time 0 to minute 30 than the wild type's.
print(names)
at30 = np.zeros(len(names))
at30[names.index("strain[T.mut]:minute[T.30]")] = 1
wald = DeseqStats(dds, contrast=at30, alpha=0.1, inference=inference, quiet=True)
wald.summary()
minute30 = pd.DataFrame({"gene": genes, "base_mean": wald.results_df["baseMean"].to_numpy(),
                         "log2fc": wald.results_df["log2FoldChange"].to_numpy(),
                         "se": wald.results_df["lfcSE"].to_numpy(), "stat": wald.results_df["stat"].to_numpy(),
                         "pvalue": wald.results_df["pvalue"].to_numpy(), "padj": wald.results_df["padj"].to_numpy()})
print(minute30.dropna(subset=["padj"]).sort_values("padj", kind="stable").head(1).to_string(index=False))
minute30.to_csv("minute30.csv", index=False)

# Take every gene's log2 fold changes.
# The fitted coefficients of each gene, the maximum likelihood estimates (no shrinkage), named
# as DESeq2's resultsNames() names them. PyDESeq2 keeps them in natural log.
named = ["Intercept", "strain_mut_vs_wt"] + [f"minute_{m}_vs_0" for m in minutes[1:]] \
    + [f"strainmut.minute{m}" for m in minutes[1:]]
betas = pd.DataFrame(dds.varm["LFC"].to_numpy() / np.log(2), columns=named)
betas.insert(0, "gene", genes)
print(named)
betas.to_csv("coefficients.csv", index=False)

# Cluster the genes by their profiles.
# The 20 genes with the smallest adjusted p-values, their changes over time and the strain
# differences in them (the intercept and the strain at time 0 left out), cut at -3 and 3, and
# clustered by rows only: the columns stay in time order.
top20 = ranked["gene"].head(20).to_numpy()
mat = betas.set_index("gene").loc[top20, named[2:]].clip(-3, 3)
mat.rename_axis("gene").reset_index().to_csv("heatmap.csv", index=False)
tree = linkage(mat.to_numpy(), "complete")
rows = dendrogram(tree, no_plot=True)["leaves"]
rdylbu = ["#4575B4", "#91BFDB", "#E0F3F8", "#FFFFBF", "#FEE090", "#FC8D59", "#D73027"]
fig = plt.figure(figsize=(5, 5))
tree_left = fig.add_axes([0.02, 0.3, 0.15, 0.65])
dendrogram(tree, ax=tree_left, orientation="left", no_labels=True, color_threshold=0, above_threshold_color="black")
tree_left.invert_yaxis()
tree_left.axis("off")
body = fig.add_axes([0.18, 0.3, 0.5, 0.65])
shown = body.imshow(mat.to_numpy()[rows], aspect="auto", vmin=-3, vmax=3,
                    cmap=LinearSegmentedColormap.from_list("rdylbu", rdylbu, N=100))
body.set_xticks(range(len(mat.columns)), list(mat.columns), rotation=90, fontsize=7)
body.set_yticks(range(len(rows)), [mat.index[i] for i in rows], fontsize=6)
body.yaxis.tick_right()
fig.colorbar(shown, cax=fig.add_axes([0.88, 0.55, 0.03, 0.35]))
save(fig, "fission_heatmap.svg")
