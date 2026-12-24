# Normalize the good cells and look at what sets them apart. The course's own code, with the tables written by us.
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


merged = ad.concat([load(s) for s in samples], keys=samples, label="sample", index_unique="_", merge="same")
merged.var["mito"] = merged.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(merged, qc_vars=["mito"], percent_top=None, inplace=True)
obs = merged.obs
good = (obs.total_counts >= 500) & (obs.n_genes >= 250) & (np.log10(obs.n_genes) / np.log10(obs.total_counts) > 0.8) & (obs.pct_counts_mito < 20)
adata_phase = merged[good].copy()
sc.pp.filter_genes(adata_phase, min_cells=10)
print(adata_phase.n_vars, "genes in", adata_phase.n_obs, "cells")


def save(name):
    plt.savefig(name, dpi=100, bbox_inches="tight")
    plt.close("all")


# Normalize the counts.
adata_phase.layers["counts"] = adata_phase.X.copy()
sc.pp.normalize_total(adata_phase)
sc.pp.log1p(adata_phase)

# Find the most variable genes.
sc.pp.highly_variable_genes(adata_phase, layer="counts", flavor="seurat_v3", n_top_genes=2000, batch_key="sample")
mean_expression = adata_phase.var["means"]
norm_variance = adata_phase.var["variances_norm"]
hvg_mask = adata_phase.var["highly_variable"]
top_genes = adata_phase.var["highly_variable_rank"].nsmallest(15).index
top = adata_phase.var.loc[top_genes, ["means", "variances", "variances_norm"]].reset_index()
top.columns = ["gene", "mean", "variance", "standardized"]
print(top)
top.to_csv("variable_genes.csv", index=False)
fig, ax = plt.subplots(figsize=(5, 8))
sns.scatterplot(x=mean_expression, y=norm_variance, ax=ax, color="blue", label="All genes")
sns.scatterplot(x=mean_expression[hvg_mask], y=norm_variance[hvg_mask], ax=ax, color="red", label="HVGs")
ax.set_xlabel("Mean Expression")
ax.set_ylabel("Normalized Variance")
ax.set_title("Mean Expression vs. Normalized Variance of Genes")
ax.set_xscale("log")
for gene in top_genes:
    ax.text(mean_expression[gene], norm_variance[gene], gene, fontsize=8, color="black")
plt.legend()
save("variable_genes.png")

# Run the principal component analysis.
sc.pp.pca(adata_phase, n_comps=50, mask_var="highly_variable")
components = pd.DataFrame({"component": range(1, 11), "sd": np.sqrt(adata_phase.uns["pca"]["variance"][:10])})
print(components)
components.to_csv("components.csv", index=False)
sc.pl.pca(adata_phase, color="sample", show=False)
save("pca_sample.png")

# Score the cell cycle.
g2m_genes = """NCAPD2 ANLN TACC3 HMMR GTSE1 NDC80 AURKA TPX2 BIRC5 G2E3 CBX5 RANGAP1 CTCF CDCA3 TTK SMC4 ECT2 CENPA CDC20 NEK2 CENPF TMPO HJURP CKS2 DLGAP5 PIMREG TOP2A
PSRC1 CDCA8 CKAP2 NUSAP1 KIF23 KIF11 KIF20B CENPE GAS2L3 KIF2C NUF2 ANP32E LBR MKI67 CCNB2 CDC25C HMGB2 CKAP2L BUB1 CDK1 CKS1B UBE2C CKAP5 AURKB CDCA2 TUBB4B JPT1""".split()
s_genes = """UBR7 RFC2 RAD51 MCM2 TIPIN MCM6 UNG POLD3 WDR76 CLSPN CDC45 CDC6 MSH2 MCM5 POLA1 MCM4 RAD51AP1 GMNN RPA2 CASP8AP2 HELLS E2F8 GINS2 PCNA NASP BRIP1 DSCC1 DTL
CDCA7 CENPU ATAD2 CHAF1B USP1 SLBP RRM1 FEN1 RRM2 EXO1 CCNE2 TYMS BLM PRIM1 UHRF1""".split()
present = set(adata_phase.var_names)
sc.tl.score_genes_cell_cycle(adata_phase, s_genes=[g for g in s_genes if g in present], g2m_genes=[g for g in g2m_genes if g in present])
first = adata_phase.obs.head(6)
scores = pd.DataFrame({"cell": [f"{s}_{c.rsplit('_', 1)[0]}" for s, c in zip(first["sample"], first.index)], "s_score": first.S_score.values, "g2m_score": first.G2M_score.values, "phase": first.phase.values})
print(scores)
scores.to_csv("scores.csv", index=False)
phases = ["G1", "G2M", "S"]
adata_phase.obs["phase"] = pd.Categorical(adata_phase.obs["phase"], phases)
sc.pl.pca(adata_phase, color="phase", show=False)
save("pca_phase.png")


def draw_split(column, groups, titles, name):
    fig, axes = plt.subplots(1, len(groups), figsize=(15, 5))
    for ax, group, title in zip(axes, groups, titles):
        sc.pl.pca(adata_phase, color=column, groups=group, ax=ax, show=False, title=title)
    plt.tight_layout()
    save(name)


draw_split("phase", phases, [p + " Phase" for p in phases], "pca_phase_split.png")

# Group the cells by their mitochondrial share.
percent = adata_phase.obs["pct_counts_mito"]
cut = np.percentile(percent, [0, 25, 50, 75, 100]) / 100
quartiles = pd.DataFrame({"share": ["least", "first quartile", "median", "mean", "third quartile", "most"], "value": [cut[0], cut[1], cut[2], percent.mean() / 100, cut[3], cut[4]]})
print(quartiles)
quartiles.to_csv("mito.csv", index=False)
levels = ["Low", "Medium", "Medium high", "High"]
adata_phase.obs["mitoFr"] = pd.cut(percent, bins=[-np.inf, 1.44, 1.99, 2.67, np.inf], labels=levels)
groups = pd.DataFrame([(p, "phase", (adata_phase.obs["phase"] == p).sum()) for p in phases] + [(g, "mitochondria", (adata_phase.obs["mitoFr"] == g).sum()) for g in levels], columns=["group", "kind", "cells"])
print(groups)
groups.to_csv("groups.csv", index=False)
sc.pl.pca(adata_phase, color="mitoFr", show=False)
save("pca_mito.png")
draw_split("mitoFr", levels, levels, "pca_mito_split.png")

# Transform each sample.
print("Scanpy has no SCTransform. The course goes on in Python with scVI, which starts from the counts.")
