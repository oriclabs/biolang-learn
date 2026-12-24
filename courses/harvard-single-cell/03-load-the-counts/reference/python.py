# Load the counts of two samples of blood cells into one AnnData object. After the course's own code.
import gzip

import anndata
import pandas as pd
import scanpy as sc


# Look at the three files.
def folder(sample):
    return f"data/{sample}_raw_feature_bc_matrix"


with gzip.open(folder("ctrl") + "/barcodes.tsv.gz", "rt") as file:
    barcodes = file.read().split()
features = pd.read_csv(folder("ctrl") + "/features.tsv.gz", sep="\t", header=None)
print(len(barcodes), "barcodes, the first is", barcodes[0])
print(features.head(6))

# Read one sample.
ctrl = sc.read_10x_mtx(folder("ctrl"))
print(ctrl)
sc.pp.filter_cells(ctrl, min_genes=100)
print(ctrl)

# Read both samples in a loop.
sample_names = ["ctrl", "stim"]
dict_ad = {}
for sample in sample_names:
    ad = sc.read_10x_mtx(folder(sample))
    sc.pp.filter_cells(ad, min_genes=100)
    ad.obs["sample"] = sample
    dict_ad[sample] = ad
sizes = pd.DataFrame({"sample": sample_names, "genes": [dict_ad[s].n_vars for s in sample_names], "cells": [dict_ad[s].n_obs for s in sample_names]})
print(sizes)
sizes.to_csv("sizes.csv", index=False)

# Put them together.
merged = anndata.concat(dict_ad.values(), join="outer", label="sample", keys=sample_names, index_unique="_")
merged.obs["nCount_RNA"] = merged.X.sum(axis=1).A1.astype(int)
print(merged)
cells = pd.concat([merged.obs.head(6), merged.obs.tail(6)])
# scanpy writes the sample behind the barcode; Seurat writes it in front.
cells.insert(0, "cell", [f"{name.rsplit('_', 1)[1]}_{name.rsplit('_', 1)[0]}" for name in cells.index])
cells = cells.rename(columns={"n_genes": "nFeature_RNA"})[["cell", "sample", "nCount_RNA", "nFeature_RNA"]]
print(cells)
cells.to_csv("cells.csv", index=False)
