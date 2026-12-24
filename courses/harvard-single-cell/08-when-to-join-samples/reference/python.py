# See why two samples of the same cells lie apart, and find best buddies by hand. The figures are the course's own code; the small example is ours.
import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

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


# Draw the samples.
adata_phase.layers["counts"] = adata_phase.X.copy()
sc.pp.normalize_total(adata_phase)
sc.pp.log1p(adata_phase)
sc.pp.highly_variable_genes(adata_phase, layer="counts", flavor="seurat_v3", n_top_genes=2000, batch_key="sample")
sc.pp.pca(adata_phase, n_comps=50, mask_var="highly_variable")
sc.pl.pca(adata_phase, color="sample", show=False)
save("pca_sample.png")

# Follow one gene.
sc.pl.embedding(adata_phase, color="LYZ", basis="pca", show=False)
save("pca_lyz.png")
scores = pd.DataFrame(adata_phase.obsm["X_pca"][:, :2], columns=["pc_1", "pc_2"])
scores["sample"] = adata_phase.obs["sample"].values
scores["lyz"] = sc.get.obs_df(adata_phase, "LYZ").values
seen = scores[scores["lyz"] > 0]
centres = seen.groupby("sample").agg(cells=("lyz", "size"), pc_1=("pc_1", "mean"), pc_2=("pc_2", "mean")).reset_index()
print(centres)
centres.to_csv("lyz.csv", index=False)

# Find best buddies.
cells = pd.DataFrame({"cell": [f"c{i}" for i in range(1, 8)] + [f"s{i}" for i in range(1, 7)], "sample": ["ctrl"] * 7 + ["stim"] * 6,
                      "type": ["T cell"] * 3 + ["monocyte"] * 3 + ["platelet"] + ["T cell"] * 3 + ["monocyte"] * 3,
                      "x": [1.0, 1.5, 1.2, 6.0, 6.5, 6.2, 4.0, 2.1, 2.4, 2.3, 7.0, 7.6, 7.1], "y": [1.0, 1.4, 1.9, 2.0, 2.6, 1.5, -3.0, 5.1, 5.3, 6.0, 6.1, 6.5, 5.4]})
ctrl = cells[cells["sample"] == "ctrl"].reset_index(drop=True)
stim = cells[cells["sample"] == "stim"].reset_index(drop=True)


def distances(a, b):
    return np.hypot(np.subtract.outer(a.x.values, b.x.values), np.subtract.outer(a.y.values, b.y.values))


apart = distances(ctrl, stim)
to_stim, to_ctrl = apart.argmin(axis=1), apart.argmin(axis=0)
pairs = [(c, s) for c, s in enumerate(to_stim) if to_ctrl[s] == c]
buddies = pd.DataFrame([(ctrl.cell[c], stim.cell[s], apart[c, s], ctrl.x[c] - stim.x[s], ctrl.y[c] - stim.y[s]) for c, s in pairs], columns=["ctrl", "stim", "distance", "shift_x", "shift_y"])
print(buddies)
buddies.to_csv("buddies.csv", index=False)

# Move the treated cells.
anchors = [s for _, s in pairs]
guide = distances(stim, stim)[:, anchors].argmin(axis=1)
moved = pd.DataFrame({"cell": stim.cell, "x": stim.x + buddies.shift_x[guide].values, "y": stim.y + buddies.shift_y[guide].values})
print(moved)
moved.to_csv("moved.csv", index=False)
