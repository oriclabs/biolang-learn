# Check whether groups of cells come from the samples, the cell cycle or poor cells, and name some of them by known genes. The course's own code, with the tables written by us.
import warnings
warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns

np.random.seed(1234)
def save(file):
    plt.savefig(file, dpi=100, bbox_inches="tight")
    plt.close("all")

adata_integrated = sc.read_h5ad("data/adata_integrated.h5ad")
obs = adata_integrated.obs
print(adata_integrated)
on_map = dict(basis="umap_scvi", show=False)
named = dict(legend_loc="on data", legend_fontsize=14, legend_fontoutline=3)

# Look at each sample.
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
sc.pl.embedding(adata_integrated, color="leiden_0.8", ax=axes[0], **on_map, **named)
sc.pl.embedding(adata_integrated, color="sample", groups="ctrl", ax=axes[1], title="Ctrl", **on_map)
sc.pl.embedding(adata_integrated, color="sample", groups="stim", ax=axes[2], title="Stim", **on_map)
save("map_by_sample.png")
cell_counts = obs.groupby(["leiden_0.8", "sample"], observed=True).size().unstack(fill_value=0)
prop_df = cell_counts.div(cell_counts.sum(axis=1), axis=0)
per_group = pd.DataFrame({"group": cell_counts.index, "ctrl": cell_counts["ctrl"].values, "stim": cell_counts["stim"].values, "share_stim": prop_df["stim"].values})
print(per_group)
per_group.to_csv("cells.csv", index=False)
plt.figure(figsize=(12, 4))
sns.countplot(data=obs, x="leiden_0.8", hue="sample")
plt.ylabel("Number of Cells")
save("cells_per_group.png")
prop_df.plot(kind="bar", stacked=True, figsize=(10, 5))
plt.ylabel("Proportion")
plt.xlabel("Leiden 0.8")
plt.legend(title="Sample", bbox_to_anchor=(1.02, 1), loc="upper left", borderaxespad=0)
save("share_per_group.png")

# Look at the cell cycle.
fig, axes = plt.subplots(1, 3, figsize=(15, 5))
for ax, phase in zip(axes, ["G1", "G2M", "S"]):
    sc.pl.embedding(adata_integrated, color=["phase"], groups=[phase], ax=ax, title=f"{phase} Phase", **on_map)
save("map_by_phase.png")

# Look at the quality of the cells.
metrics = ["total_counts", "n_genes", "S_score", "G2M_score", "mito_ratio", "leiden_0.8"]
sc.pl.embedding(adata_integrated, color=metrics, sort_order=True, legend_loc="on data", size=8, ncols=2, **on_map)
save("metrics.png")
medians = obs.groupby("leiden_0.8", observed=True)[["total_counts", "n_genes", "mito_ratio"]].median().reset_index()
medians.columns = ["group", "molecules", "genes", "mito"]
print(medians)
medians.to_csv("quality.csv", index=False)
sns.boxplot(data=obs, x="leiden_0.8", y="n_genes", hue="leiden_0.8", legend=False)
save("genes_per_group.png")

# Look at the components.
for i in range(16):
    obs[f"PC{i + 1}_score"] = adata_integrated.obsm["X_pca"][:, i]
fig, axes = plt.subplots(4, 4, figsize=(16, 16))
for i, ax in enumerate(axes.flat):
    sc.pl.embedding(adata_integrated, color=f"PC{i + 1}_score", ax=ax, title=f"PC{i + 1}", **on_map)
save("components.png")
sc.pl.embedding(adata_integrated, color=["PC3_score", "leiden_0.8"], legend_loc="on data", **on_map)
save("component_2.png")
rows = []
for k in range(5):
    order = np.argsort(adata_integrated.varm["PCs"][:, k])
    genes = adata_integrated.var_names
    rows.append({"component": f"PC_{k + 1}", "positive": " ".join(genes[order[::-1][:5]]), "negative": " ".join(genes[order[:5]])})
top = pd.DataFrame(rows)
print(top)
top.to_csv("genes.csv", index=False)

# Look at known genes.
sc.pl.embedding(adata_integrated, color="leiden_0.8", legend_loc="on data", **on_map)
save("map.png")
markers = {
    "CD14+ monocytes": ["CD14", "LYZ"],
    "FCGR3A+ monocyte": ["FCGR3A", "MS4A7"],
    "Macrophages": ["MARCO", "ITGAM", "ADGRE1"],
    "Conventional dendritic": ["FCER1A", "CST3"],
    "Plasmacytoid dendritic": ["IL3RA", "GZMB", "SERPINF1", "ITM2C"],
}
for file, genes in zip(["cd14", "fcgr3a", "macrophages", "conventional", "plasmacytoid"], markers.values()):
    sc.pl.embedding(adata_integrated, color=["leiden_0.8"] + genes, legend_loc="on data", ncols=2, **on_map)
    save(f"{file}.png")
sc.pl.violin(adata_integrated, keys=markers["Macrophages"], groupby="leiden_0.8", show=False)
save("macrophages_violin.png")

# Draw all of them at once.
sc.pl.dotplot(adata_integrated, markers, groupby="leiden_0.8", show=False)
save("dots.png")
shown = ["CD14", "LYZ", "FCGR3A", "MS4A7", "FCER1A", "CST3", "IL3RA", "GZMB"]
seen = sc.get.obs_df(adata_integrated, shown) > 0
wide = (100 * seen.groupby(obs["leiden_0.8"], observed=True).mean()).rename_axis("group").reset_index()
print(wide)
wide.to_csv("percent.csv", index=False)
