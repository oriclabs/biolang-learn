# Group the cells of two samples with scVI and the Leiden method, and draw them on a map. The course's own code, with the tables written by us.
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scvi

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


# Join the samples.
adata_phase.layers["counts"] = adata_phase.X.copy()
sc.pp.normalize_total(adata_phase)
sc.pp.log1p(adata_phase)
sc.pp.highly_variable_genes(adata_phase, layer="counts", flavor="seurat_v3", n_top_genes=2000, batch_key="sample")
sc.pp.pca(adata_phase, n_comps=50, mask_var="highly_variable")
g2m_genes = """NCAPD2 ANLN TACC3 HMMR GTSE1 NDC80 AURKA TPX2 BIRC5 G2E3 CBX5 RANGAP1 CTCF CDCA3 TTK SMC4 ECT2 CENPA CDC20 NEK2 CENPF TMPO HJURP CKS2 DLGAP5 PIMREG TOP2A
PSRC1 CDCA8 CKAP2 NUSAP1 KIF23 KIF11 KIF20B CENPE GAS2L3 KIF2C NUF2 ANP32E LBR MKI67 CCNB2 CDC25C HMGB2 CKAP2L BUB1 CDK1 CKS1B UBE2C CKAP5 AURKB CDCA2 TUBB4B JPT1""".split()
s_genes = """UBR7 RFC2 RAD51 MCM2 TIPIN MCM6 UNG POLD3 WDR76 CLSPN CDC45 CDC6 MSH2 MCM5 POLA1 MCM4 RAD51AP1 GMNN RPA2 CASP8AP2 HELLS E2F8 GINS2 PCNA NASP BRIP1 DSCC1 DTL
CDCA7 CENPU ATAD2 CHAF1B USP1 SLBP RRM1 FEN1 RRM2 EXO1 CCNE2 TYMS BLM PRIM1 UHRF1""".split()
present = set(adata_phase.var_names)
sc.tl.score_genes_cell_cycle(adata_phase, s_genes=[g for g in s_genes if g in present], g2m_genes=[g for g in g2m_genes if g in present])
adata_phase.obs["mitoFr"] = pd.cut(adata_phase.obs["pct_counts_mito"], bins=[-np.inf, 1.44, 1.99, 2.67, np.inf], labels=["Low", "Medium", "Medium high", "High"])

scvi.settings.seed = 0
adata_integrated = adata_phase.copy()
scvi.model.SCVI.setup_anndata(adata_integrated, layer="counts", batch_key="sample", categorical_covariate_keys=["phase", "mitoFr"])
model = scvi.model.SCVI(adata_integrated, n_layers=2, n_latent=30, gene_likelihood="nb")
model.train(max_epochs=100, enable_progress_bar=False)
adata_integrated.obsm["X_scvi"] = model.get_latent_representation()

# Look at the components.
sc.pl.pca_loadings(adata_integrated, components="1,2,3", show=False)
save("loadings.png")

# Choose how many components.
sc.pl.pca_variance_ratio(adata_integrated, n_pcs=50, log=True, show=False)
save("elbow.png")

# Connect each cell to its neighbours.
sc.pp.neighbors(adata_integrated, use_rep="X_scvi", key_added="scvi", random_state=1234)
print(adata_integrated.obsp)

# Draw a map of the cells.
sc.tl.umap(adata_integrated, neighbors_key="scvi", key_added="umap_scvi", random_state=1234)
sc.pl.embedding(adata_integrated, color="sample", basis="umap_scvi", show=False)
save("map_sample.png")

# Group the cells.
resolutions = [0.4, 0.6, 0.8, 1.0, 1.4]
for res in resolutions:
    sc.tl.leiden(adata_integrated, flavor="igraph", n_iterations=2, neighbors_key="scvi", resolution=res, key_added=f"leiden_{res}")
found = pd.DataFrame({"resolution": resolutions, "groups": [adata_integrated.obs[f"leiden_{r}"].nunique() for r in resolutions]})
print(found)
found.to_csv("groups.csv", index=False)
sizes = adata_integrated.obs["leiden_0.8"].value_counts().rename_axis("group").reset_index(name="cells")
sizes["group"] = sizes["group"].astype(int) + 1
print(sizes)
sizes.to_csv("sizes.csv", index=False)
for res in [0.8, 0.4]:
    sc.pl.embedding(adata_integrated, color=f"leiden_{res}", basis="umap_scvi", legend_loc="on data", legend_fontsize=14, legend_fontoutline=3, show=False)
    save(f"map_{res}.png")
