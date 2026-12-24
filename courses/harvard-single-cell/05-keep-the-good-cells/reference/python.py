# Measure the quality of every cell, look at it, and keep the good cells and genes. The course's own code, with the tables written by us.
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

samples = ["ctrl", "stim"]


def load(s):
    one = sc.read_10x_mtx(f"data/{s}_raw_feature_bc_matrix")
    sc.pp.filter_cells(one, min_genes=100)
    return one


merged_adata = ad.concat([load(s) for s in samples], keys=samples, label="sample", index_unique="_", merge="same")

# Measure each cell.
merged_adata.var["mito"] = merged_adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(merged_adata, qc_vars=["mito"], percent_top=None, inplace=True)
merged_adata.obs["log10GenesPerUMI"] = np.log10(merged_adata.obs["n_genes"]) / np.log10(merged_adata.obs["total_counts"])
merged_adata.obs["mito_ratio"] = merged_adata.obs["pct_counts_mito"] / 100
cells = merged_adata.obs
first = cells.head(6)
measures = pd.DataFrame({"cell": [f"{s}_{c.rsplit('_', 1)[0]}" for s, c in zip(first["sample"], first.index)], "sample": first["sample"].values, "nCount_RNA": first.total_counts.values.astype(int),
                         "nFeature_RNA": first.n_genes.values, "log10GenesPerUMI": first.log10GenesPerUMI.values, "mitoRatio": first.mito_ratio.values})
print(measures)
measures.to_csv("measures.csv", index=False)


# Draw the measures.
def draw(obs, prefix, genes_limit):
    fig, ax = plt.subplots()
    sns.countplot(data=obs, x="sample", hue="sample", ax=ax)
    ax.set_title("Number of Cells per Sample")
    for container in ax.containers:
        ax.bar_label(container)
    fig.savefig(f"{prefix}_cells.svg")
    for file, column, title, limit, log in [("umis", "total_counts", "Total Counts", 500, True), ("genes", "n_genes", "Genes per Cell", genes_limit, True),
                                            ("complexity", "log10GenesPerUMI", "Complexity", 0.8, False), ("mito", "mito_ratio", "Mitochondrial Ratio", 0.2, False)]:
        fig, ax = plt.subplots()
        sns.histplot(obs, x=column, hue="sample", log_scale=log, alpha=0.2, ax=ax)
        ax.set_title(title)
        ax.axvline(limit, color="black")
        fig.savefig(f"{prefix}_{file}.svg")
    g = sns.FacetGrid(obs.sort_values("mito_ratio", ascending=True), col="sample", height=5)
    g.map_dataframe(sns.scatterplot, x="total_counts", y="n_genes", hue="mito_ratio", palette="viridis")
    for ax in g.axes.flat:
        ax.set(xscale="log", yscale="log")
    g.refline(x=500, y=300)
    plt.colorbar(g.axes[0, 0].collections[0], ax=g.axes, label="mito_ratio")
    g.savefig(f"{prefix}_joint.png")
    plt.close("all")


draw(cells, "all", 300)

# Keep the good cells.
good = (cells.total_counts >= 500) & (cells.n_genes >= 250) & (cells.log10GenesPerUMI > 0.8) & (cells.mito_ratio < 0.2)
filtered_adata = merged_adata[good].copy()
print(filtered_adata.n_obs, "of", merged_adata.n_obs, "cells are kept")

# Keep the genes seen in ten cells or more.
# The course has min_counts=10 here, which counts molecules, not cells.
sc.pp.filter_genes(filtered_adata, min_cells=10)
print(filtered_adata.n_vars, "of", merged_adata.n_vars, "genes are kept")

# Look again.
clean = filtered_adata.obs
draw(clean, "clean", 250)
summary = pd.DataFrame([{"sample": s, "before": (cells["sample"] == s).sum(), "after": (clean["sample"] == s).sum(),
                         "umis_before": cells.total_counts[cells["sample"] == s].median(), "umis_after": clean.total_counts[clean["sample"] == s].median(),
                         "genes_before": cells.n_genes[cells["sample"] == s].median(), "genes_after": clean.n_genes[clean["sample"] == s].median()} for s in samples])
print(summary.to_string())
summary.to_csv("summary.csv", index=False)
pd.DataFrame({"what": ["cells", "genes"], "before": merged_adata.shape, "after": filtered_adata.shape}).to_csv("size.csv", index=False)
