"""The same plots with PyDESeq2, the Python version of DESeq2, scipy and matplotlib.

Biopython has no RNA-seq tools, so there is no Biopython version of this lesson.
"""
import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.cluster.hierarchy import dendrogram, linkage

# ggplot's colours for the groups in sorted order, pheatmap's for the bar above the columns,
# and the course's six yellows to reds.
GROUPS = {"control": "#F8766D", "knockdown": "#00BA38", "overexpression": "#619CFF"}
PHEATMAP_GROUPS = {"control": "#00DAE0", "overexpression": "#FF9289"}
YELLOW_RED = ["#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"]


def volcano_plot(volcano, file, named=()):
    """Every gene's change against how sure it is. An adjusted p-value of 0 is infinitely
    sure: it is drawn at the top edge, as ggplot draws it."""
    sure = -np.log10(volcano["padj"].where(volcano["padj"] > 0))
    top = sure.max() * 1.05
    sure = sure.fillna(top)
    figure, axes = plt.subplots(figsize=(6, 6))
    axes.scatter(volcano["shrunk"], sure, s=10, clip_on=False,
                 c=np.where(volcano["changes"] == "yes", "#00BFC4", "#F8766D"))
    for gene in named:
        axes.annotate(gene, (volcano.at[gene, "shrunk"], sure[gene]), xytext=(4, 4), textcoords="offset points",
                      fontsize=9)
    axes.set_ylim(-top * 0.05, top)
    axes.set_title("Mov10 overexpression", fontsize=18)
    axes.set_xlabel("log2 fold change", fontsize=14)
    axes.set_ylabel("-log10 adjusted p-value", fontsize=14)
    figure.tight_layout()
    figure.savefig(file, dpi=144)
    plt.close(figure)


if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3},
                           index=counts.columns)

    # Get the changes and the normalized counts.
    work = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group", inference=work, quiet=True)
    dds.deseq2()
    test = DeseqStats(dds, contrast=["group", "overexpression", "control"], alpha=0.05, inference=work, quiet=True)
    test.summary()
    padj = test.results_df["padj"].copy()
    test.lfc_shrink(coeff="group[T.overexpression]")
    genes = pd.DataFrame({"shrunk": test.results_df["log2FoldChange"], "padj": padj})
    changed = genes[(genes["padj"] < 0.05) & (genes["shrunk"].abs() > 0.58)]
    print(f"change by half or more: {len(changed)} genes")
    normalized = pd.DataFrame(dds.layers["normed_counts"].T, index=counts.index, columns=counts.columns)

    # Plot one gene.
    one = pd.DataFrame({"sample": counts.columns, "group": samples["group"].values,
                        "count": normalized.loc["MOV10"].values + 0.5})
    for sample, count in zip(one["sample"], one["count"]):
        print(f"{sample} {count:.1f}")
    place = one["group"].map({g: i for i, g in enumerate(GROUPS)})
    figure, axes = plt.subplots(figsize=(6, 6))
    axes.scatter(place + np.random.default_rng(1).uniform(-0.05, 0.05, 8), one["count"], facecolors="none",
                 edgecolors="black")
    axes.set(yscale="log", title="MOV10", xlabel="group", ylabel="normalized count", xlim=(-0.5, 2.5))
    axes.set_xticks(range(3), GROUPS)
    figure.savefig("one_gene.svg")
    figure, axes = plt.subplots(figsize=(7, 5))
    axes.grid(color="#EBEBEB")
    axes.set_axisbelow(True)
    for group, colour in GROUPS.items():
        axes.scatter(place[one["group"] == group], one["count"][one["group"] == group], color=colour, label=group)
    # The samples of a group lie close together: each name goes beside its point, lifted clear of the last.
    for _, rows in one.assign(place=place).sort_values("count").groupby("group"):
        last = -np.inf
        for sample, group, count, at in rows.itertuples(index=False):
            last = max(count, last + 1700)
            axes.annotate(sample, (at, count), xytext=(at + 0.08, last), va="center", color=GROUPS[group])
    axes.set(title="MOV10", xlabel="group", ylabel="count", xlim=(-0.5, 2.5))
    axes.set_xticks(range(3), GROUPS)
    axes.legend(title="group", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    figure.tight_layout()
    figure.savefig("one_gene_named.svg")

    # Plot the 20 surest genes.
    surest = genes["padj"].dropna().sort_values(kind="stable").index
    top = normalized[normalized.index.isin(surest[:20])]
    order = sorted(top.index)
    figure, axes = plt.subplots(figsize=(7, 5))
    axes.grid(color="#EBEBEB")
    axes.set_axisbelow(True)
    for group, colour in GROUPS.items():
        for i, sample in enumerate(counts.columns[samples["group"] == group]):
            axes.scatter(range(20), top.loc[order, sample], color=colour, label=group if i == 0 else None, s=16)
    axes.set(yscale="log", title="Top 20 Significant DE Genes", xlabel="Genes", ylabel="log10 Normalized Counts")
    axes.set_xticks(range(20), order, rotation=45, ha="right")
    axes.legend(title="group", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    figure.tight_layout()
    figure.savefig("top_20.svg")

    # Draw every gene that changes as a heatmap.
    # Each gene as its distance from its own mean, in standard deviations.
    level = normalized.loc[normalized.index.isin(changed.index), ["OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3"]]
    z = level.sub(level.mean(axis=1), axis=0).div(level.std(axis=1), axis=0)
    rows, columns = linkage(z.values, "complete"), linkage(z.values.T, "complete")
    figure = plt.figure(figsize=(6, 7))
    side = figure.add_axes([0.03, 0.08, 0.12, 0.74])
    above = figure.add_axes([0.16, 0.87, 0.55, 0.1])
    down = dendrogram(rows, ax=side, orientation="left", color_threshold=0, above_threshold_color="black",
                      no_labels=True)["leaves"]
    across = dendrogram(columns, ax=above, color_threshold=0, above_threshold_color="black", no_labels=True)["leaves"]
    side.invert_yaxis()
    side.set_axis_off()
    above.set_axis_off()
    names = z.columns[across]
    bar = figure.add_axes([0.16, 0.83, 0.55, 0.03])
    bar.imshow([[matplotlib.colors.to_rgb(PHEATMAP_GROUPS[samples.at[n, "group"]]) for n in names]], aspect="auto")
    bar.set_axis_off()
    cells = figure.add_axes([0.16, 0.08, 0.55, 0.74])
    image = cells.imshow(z.values[np.ix_(down, across)], cmap=ListedColormap(YELLOW_RED), aspect="auto",
                         interpolation="nearest", vmin=-abs(z.values).max(), vmax=abs(z.values).max())
    cells.set_xticks(range(6), names, rotation=90)
    cells.set_yticks([])
    cells.tick_params(length=0)
    figure.colorbar(image, cax=figure.add_axes([0.76, 0.6, 0.03, 0.2]))
    figure.savefig("heatmap.png", dpi=144)

    # Draw a volcano plot.
    volcano = genes.dropna(subset=["padj"]).copy()
    volcano["changes"] = np.where((volcano["padj"] < 0.05) & (volcano["shrunk"].abs() >= 0.58), "yes", "no")
    volcano_plot(volcano, "volcano.png")

    # Name the ten surest genes.
    print("surest:", *surest[:10])
    volcano_plot(volcano, "volcano_named.png", surest[:10])

    # Save the results.
    one.to_csv("one_gene.csv", index=False)
    top.rename_axis("gene").to_csv("top_20.csv")
    z.rename_axis("gene").to_csv("heatmap.csv")
    volcano.rename_axis("gene").to_csv("volcano.csv")
    print("saved one_gene.csv, top_20.csv, heatmap.csv, volcano.csv and the plots")
