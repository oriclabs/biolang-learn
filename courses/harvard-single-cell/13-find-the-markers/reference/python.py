# Find the genes that mark each group of cells, compare close groups, and name the groups. The course's own code, with the tables written by us.
import warnings
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

np.random.seed(1234)
def save(file):
    plt.savefig(file, dpi=100, bbox_inches="tight")
    plt.close("all")

adata_integrated = sc.read_h5ad("data/adata_integrated.h5ad")
sc.pl.embedding(adata_integrated, color="leiden_0.8", basis="umap_scvi", legend_loc="on data", legend_fontsize=14, legend_fontoutline=3, show=False)
save("groups.png")

# Compare each group with all other cells.
sc.tl.rank_genes_groups(adata_integrated, layer="log", groupby="leiden_0.8", reference="rest", method="wilcoxon", corr_method="benjamini-hochberg", key_added="all_clusters")
markers = sc.get.rank_genes_groups_df(adata_integrated, group=None, key="all_clusters")
markers_filtered = markers[~markers["names"].str.startswith(("RPS", "RPL"))]
best = markers_filtered.groupby("group", observed=True)["names"].apply(lambda g: pd.Series(g.values[:3], index=["first", "second", "third"])).unstack().reset_index()
print(best)

# Add what each gene is.
annotations = pd.read_csv("data/annotation.csv")
first = markers_filtered.head(6).merge(annotations[["gene_name", "description"]].drop_duplicates("gene_name"), how="left", left_on="names", right_on="gene_name")
print(first[["group", "names", "logfoldchanges", "description"]])

# Find markers that hold in both samples.
print("Scanpy has no such test.")

# Look at the states of the T cells.
adata_subset = adata_integrated[adata_integrated.obs["leiden_0.8"].isin(["0", "1", "4", "6"])].copy()
states = {
    "CD4+ T cells": ["CD3D", "IL7R", "CCR7"],
    "Naive T cells": ["CCR7", "SELL"],
    "Activated T cells": ["CREM", "CD69"],
    "Heat shock proteins": ["HSPH1", "HSPE1"],
    "DNA damage repair": ["DNAJB1"]}
sc.pl.dotplot(adata_subset, states, groupby="leiden_0.8", swap_axes=True, figsize=(10, 6), show=False)
save("t_cells.png")

# Compare one group with its neighbours.
sc.tl.rank_genes_groups(adata_subset, layer="log", groupby="leiden_0.8", groups=["1"], reference="rest", method="wilcoxon", corr_method="benjamini-hochberg", key_added="cd4t")
cd4_tcells = sc.get.rank_genes_groups_df(adata_subset, group="1", key="cd4t")
cd4_tcells = cd4_tcells[~cd4_tcells["names"].str.startswith(("RPS", "RPL"))]
print(cd4_tcells.head())
print(cd4_tcells[cd4_tcells["names"].isin(["SELL", "CCR7", "CREM"])])

# Name the groups.
cluster_to_celltype = {
    "0": "Naive CD4+ T cells", "1": "Activated T cells", "2": "CD14+ monocytes", "3": "Conventional dendritic cells",
    "4": "Stressed cells / Unknown", "5": "Plasmacytoid dendritic cells", "6": "CD4+ T cells", "7": "Stressed cells / Unknown",
    "8": "CD8+ T cells", "9": "NK cells", "10": "B cells", "11": "B cells", "12": "CD14+ monocytes",
    "13": "FCGR3A+ monocytes", "14": "T cells", "15": "Megakaryocytes", "16": "T cells"}
adata_integrated.obs["celltype"] = adata_integrated.obs["leiden_0.8"].astype(str).map(cluster_to_celltype)
on_data = dict(color="celltype", basis="umap_scvi", legend_loc="on data", legend_fontsize=7, legend_fontoutline=2, show=False)
sc.pl.embedding(adata_integrated, **on_data)
save("named.png")
adata_subset_labeled = adata_integrated[adata_integrated.obs["celltype"] != "Stressed cells / Unknown"]
sc.pl.embedding(adata_subset_labeled, **on_data)
save("without_stressed.png")

# Compare the samples.
print(pd.crosstab(adata_subset_labeled.obs["celltype"], adata_subset_labeled.obs["sample"]))
