# The rnaseqGene workflow's "The DESeqDataSet object, sample information and the design
# formula" in Python: rdata reads the airway package's gse.rda, pandas keeps the factors as
# ordered categories, and PyDESeq2's DeseqDataSet holds the counts, samples and design.
import warnings

import numpy as np
import pandas as pd
import rdata
from pydeseq2.dds import DeseqDataSet


def show(f):
    """A factor as R prints it: its values, then its levels in order."""
    print(" ".join(f.astype(str)) + "\nLevels: " + " ".join(f.cat.categories))


# Look at the samples.
with warnings.catch_warnings():
    # rdata has no Python class for Bioconductor's: it gives their parts as they are stored.
    warnings.simplefilter("ignore")
    gse = rdata.conversion.convert(rdata.parser.parse_file("data/gse.rda"))["gse"]
col_data = {k: pd.Series(v) if isinstance(v, pd.Categorical) else v for k, v in gse.colData.listData.items()}
print(f"sample columns: {' '.join(sorted(col_data))}")
show(col_data["donor"])
show(col_data["condition"])

# Rename the columns.
cell = col_data["donor"]
dex = col_data["condition"]

# Rename the levels.
# New names in the same order: renaming must never reorder.
print("levels: " + " ".join(dex.cat.categories))
dex = dex.cat.rename_categories({"Untreated": "untrt", "Dexamethasone": "trt"})

# Choose the reference level.
dex = dex.cat.reorder_categories(["untrt"] + [c for c in dex.cat.categories if c != "untrt"])
show(dex)

# Count the reads.
counts = gse.assays.data.listData["counts"]
genes = [str(n) for n in gse.rowRanges.ranges.NAMES]
samples = [str(s) for s in gse.colData.rownames]
values = counts.values
print("  ".join(f"{s} {round(n / 1e6, 1)}" for s, n in zip(samples, values.sum(axis=0))))

# Make the DESeqDataSet.
# PyDESeq2 wants whole counts with a row per sample; np.rint rounds an exact half to even, as R.
info = pd.DataFrame({"cell": pd.Categorical(cell.astype(str), categories=list(cell.cat.categories)),
                     "dex": pd.Categorical(dex.astype(str), categories=list(dex.cat.categories))}, index=samples)
info.index.name = "sample"
whole = pd.DataFrame(np.rint(values).astype(np.int64).T, index=samples, columns=genes)
# A category's first level is the reference, as in R.
design = "~ cell + dex"
dds = DeseqDataSet(counts=whole, metadata=info, design=design, quiet=True)
print(f"dds: {dds.n_vars} genes x {dds.n_obs} samples, design ~ cell + dex")
matrix = dds.obsm["design_matrix"]
print(f"coefficients [{', '.join(matrix.columns)}]")
print(matrix)
info.reset_index().to_csv("samples.csv", index=False)
named = matrix.copy()
named.columns = [c.replace("Intercept", "(Intercept)").replace("[T.", "").replace("]", "") for c in matrix.columns]
named.index.name = "sample"
named.reset_index().to_csv("design.csv", index=False)

# Start from a count matrix.
count_data = pd.DataFrame(np.rint(values).astype(np.int64), index=genes, columns=samples)
print(count_data.head(3))
print(f"columns match the samples: {str(list(count_data.columns) == list(info.index)).lower()}")
dds_mat = DeseqDataSet(counts=count_data.T, metadata=info, design=design, quiet=True)
print(f"the same counts: {str(bool((dds_mat.X == dds.X).all())).lower()}")
total = np.asarray(dds.X).sum(axis=1)
print("whole reads: " + ", ".join(f"{s} {t}" for s, t in zip(samples, total)))
