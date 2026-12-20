# The rnaseqGene workflow's "Differential expression analysis" in Python: rdata reads the
# airway package's gse.rda, and PyDESeq2 fits DESeq2's model and runs its Wald tests.
# PyDESeq2 takes no transcript lengths, so its size factors are those of the counts alone.
import warnings

import numpy as np
import pandas as pd
import rdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats


def table_of(res, file):
    pd.DataFrame({"gene": res.index, "base_mean": res["baseMean"].to_numpy(), "log2fc": res["log2FoldChange"].to_numpy(),
                  "se": res["lfcSE"].to_numpy(), "stat": res["stat"].to_numpy(), "pvalue": res["pvalue"].to_numpy(),
                  "padj": res["padj"].to_numpy()}).to_csv(file, index=False)


def test(contrast, **options):
    stats = DeseqStats(dds, contrast=contrast, inference=inference, quiet=True, **options)
    stats.summary()
    return stats.results_df


def show(name, res, alpha=0.1):
    found = res["padj"] < alpha
    up, down = (found & (res["log2FoldChange"] > 0)).sum(), (found & (res["log2FoldChange"] < 0)).sum()
    print(f"{name}: up {up} down {down} low counts {res['padj'].isna().sum()}")


def first_rows(res):
    for gene, g in res.head(5).iterrows():
        print(f"  {gene} {g.baseMean:.4f} {g.log2FoldChange:.6f} {g.lfcSE:.6f} {g.stat:.6f} {g.pvalue:.5e}")


# The DESeqDataSet of the earlier lessons, with the genes that have enough reads.
with warnings.catch_warnings():
    # rdata has no Python class for Bioconductor's: it gives their parts as they are stored.
    warnings.simplefilter("ignore")
    gse = rdata.conversion.convert(rdata.parser.parse_file("data/gse.rda"))["gse"]
col_data = gse.colData.listData
samples = [str(s) for s in gse.colData.rownames]
genes_all = np.array([str(n) for n in gse.rowRanges.ranges.NAMES])
renamed = {"Untreated": "untrt", "Dexamethasone": "trt"}
info = pd.DataFrame({"cell": pd.Categorical(np.asarray(col_data["donor"]).astype(str)),
                     "dex": pd.Categorical([renamed[str(v)] for v in col_data["condition"]],
                                           categories=["untrt", "trt"])}, index=samples)
counts_all = np.rint(gse.assays.data.listData["counts"].values).astype(np.int64)
keep = (counts_all >= 10).sum(axis=1) >= 4
counts = pd.DataFrame(counts_all[keep].T, index=samples, columns=genes_all[keep])
print(f"genes: {counts.shape[1]}")

# Run the differential expression pipeline.
# deseq2() estimates the size factors and dispersions and fits each gene's model.
inference = DefaultInference(n_cpus=1)
dds = DeseqDataSet(counts=counts, metadata=info, design="~ cell + dex", inference=inference, quiet=True)
dds.deseq2()

# Build the results table.
res = test(["dex", "trt", "untrt"], alpha=0.1)
print("dex: trt versus untrt")
first_rows(res)
show("dex trt vs untrt, padj < 0.1", res)
table_of(res, "results.csv")

# Lower the false discovery rate.
res05 = test(["dex", "trt", "untrt"], alpha=0.05)
below = (res05["padj"] < 0.05).sum()
print(f"padj < 0.05 with alpha 0.05: {below} TRUE, {res05['padj'].notna().sum() - below} FALSE")

# Raise the fold change threshold.
lfc1 = test(["dex", "trt", "untrt"], alpha=0.1, lfc_null=1, alt_hypothesis="greaterAbs")
below = (lfc1["padj"] < 0.1).sum()
print(f"padj < 0.1 with lfcThreshold 1: {below} TRUE, {lfc1['padj'].notna().sum() - below} FALSE")
table_of(lfc1, "lfc1.csv")

# Compare two cell lines.
by_cell = test(["cell", "N061011", "N61311"], alpha=0.1)
print("cell: N061011 versus N61311")
first_rows(by_cell)
show("cell N061011 vs N61311, padj < 0.1", by_cell)
table_of(by_cell, "cell.csv")

# Correct for multiple testing.
tested = res["pvalue"].notna().sum()
low_p = (res["pvalue"] < 0.05).sum()
print(f"p below 0.05: {low_p} of {tested} tested")
print(f"by chance alone up to {round(tested * 0.05)}, {round(tested * 0.05 / low_p * 100)}% of them")
print(f"padj below 0.1: {(res['padj'] < 0.1).sum()}")

# Find the strongest changes.
sig = res[res["padj"] < 0.1]
down = sig.sort_values("log2FoldChange", kind="stable").head(6).assign(direction="down")
up = sig.sort_values("log2FoldChange", ascending=False, kind="stable").head(6).assign(direction="up")
strongest = pd.concat([down, up])
for gene, g in strongest.iterrows():
    print(f"  {g.direction} {gene} {g.baseMean:.4f} {g.log2FoldChange:.5f} padj {g.padj:.5e}")
pd.DataFrame({"gene": strongest.index, "direction": strongest["direction"].to_numpy(),
              "base_mean": strongest["baseMean"].to_numpy(), "log2fc": strongest["log2FoldChange"].to_numpy(),
              "padj": strongest["padj"].to_numpy()}).to_csv("strongest.csv", index=False)
print("saved results.csv, lfc1.csv, cell.csv and strongest.csv")
