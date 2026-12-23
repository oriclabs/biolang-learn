# The same steps in Python: pandas asks the table, anndata reads the files.
import anndata, numpy as np, pandas as pd, scipy.sparse as sp


def save(table, file):
    table.to_csv(file, index=False)


# Look at the table of cells.
metadata = pd.read_parquet("data/metadata.parquet")
print(metadata.shape)


# Count what is there.
def tally(rows, by, first, name):
    n = rows[by].value_counts()
    return pd.DataFrame({first: n.index, name: n.values})


studies = tally(metadata[["tissue_groups", "dataset_id"]].drop_duplicates(), "tissue_groups", "tissue", "studies")
print(studies.head())
save(studies, "studies.csv")
save(tally(metadata[["imputed_ethnicity", "dataset_id"]].drop_duplicates(), "imputed_ethnicity", "origin", "studies"), "origins.csv")
save(tally(metadata, "tissue_groups", "tissue", "cells"), "tissues.csv")

# Choose cells.
lung = metadata.tissue_groups == "respiratory system"
wanted = metadata[(metadata.cell_type_unified_ensemble == "cd4 tcm") & lung]
print(len(wanted), "cells are wanted")


# Fetch their counts.
def fetched(rows):
    out = []
    for file, mine in rows.groupby("file_id_cellNexus_single_cell"):
        whole = anndata.read_h5ad(f"data/{file}")
        part = whole[mine.cell_id.astype(int).astype(str)].copy()
        part.obs_names = [f"{file} {n}" for n in part.obs_names]
        out.append(part)
    return anndata.concat(out)


found = fetched(wanted)
print(found)

# Look at one gene.
total = np.asarray(found.X.sum(axis=1)).ravel()
fcn1 = found[:, "ENSG00000085265"].X.toarray().ravel() / total * 1e6
save(pd.DataFrame({"cell": found.obs_names, "total": total, "fcn1": fcn1}), "cells.csv")
print("FCN1 is on in", (fcn1 > 0).sum(), "of", len(fcn1), "cells,", fcn1.mean(), "per million on average")

# Check what you got.
t = pd.DataFrame({"file": found.obs_names.str[:8], "total": total})
files = t.groupby("file").total.agg(cells="size", median_total="median", whole=lambda x: (np.abs(x - x.round()) < 1e-6).sum()).reset_index()
print(files)
save(files, "files.csv")

# Ask for a rare group.
good = metadata[~metadata.empty_droplet.astype(bool) & metadata.alive.astype(bool) & (metadata["scDblFinder.class"] != "doublet")]
rare = good[(good.tissue_groups == "respiratory system") & (good.cell_type_unified_ensemble == "t cd4") & (good.imputed_ethnicity == "East Asian")]
print(len(good), "good cells,", len(rare), "of the rare group")
group = fetched(rare)
save(pd.DataFrame({"cell": group.obs_names, "total": np.asarray(group.X.sum(axis=1)).ravel()}), "rare.csv")
