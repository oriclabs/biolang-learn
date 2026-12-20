# The rnaseqGene workflow's "Annotating and exporting results" in Python: rdata reads the
# airway package's gse.rda, PyDESeq2 fits DESeq2's model, tests it and shrinks the fold changes
# with apeglm's prior, sqlite3 reads org.Hs.eg.db's database as AnnotationDbi's mapIds does,
# and matplotlib draws the genome tracks Gviz draws. PyDESeq2 takes no transcript lengths, so
# its size factors are those of the counts alone, and its most surely changed gene is another.
import sqlite3
import tarfile
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from matplotlib.patches import Polygon
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

# The DESeqDataSet of the earlier lessons, fitted and tested, and where each gene lies.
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
inference = DefaultInference(n_cpus=1)
dds = DeseqDataSet(counts=counts, metadata=info, design="~ cell + dex", inference=inference, quiet=True)
dds.deseq2()
stats = DeseqStats(dds, contrast=["dex", "trt", "untrt"], inference=inference, quiet=True)
stats.summary()
res = stats.results_df.copy()
top_gene = res["padj"].idxmin()


# rowRanges keeps each gene's chromosome and strand run-length encoded.
def unrun(rle):
    return np.repeat(np.asarray(rle.values).astype(str), np.asarray(rle.lengths))


rr = gse.rowRanges
start = np.asarray(rr.ranges.start)
ranges = pd.DataFrame({"chrom": unrun(rr.seqnames), "start": start,
                       "end": start + np.asarray(rr.ranges.width) - 1, "strand": unrun(rr.strand)},
                      index=genes_all)[keep]

# Name the genes.
# Bioconductor's org.Hs.eg.db is a SQLite file inside the package. mapIds(..., multiVals =
# "first") gives each key the first match in the order the key's table lists them.
database = Path("data/org.Hs.eg.sqlite")
if not database.exists():
    with tarfile.open("data/org.Hs.eg.db_3.22.0.tar.gz") as archive:
        member = archive.getmember("org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite")
        database.write_bytes(archive.extractfile(member).read())
hs = sqlite3.connect(f"file:{database}?mode=ro", uri=True)


def first_of(table, field):
    rows = hs.execute(f"SELECT ensembl_id, {field}, MIN(ensembl.rowid) FROM ensembl JOIN {table} USING (_id) "
                      "GROUP BY ensembl_id").fetchall()
    return {key: value for key, value, _ in rows}


# The Ensembl IDs carry a version after the dot, which the database does not use.
ids = res.index.str.slice(0, 15)
res["symbol"] = ids.map(first_of("gene_info", "symbol"))
res["entrez"] = ids.map(first_of("genes", "gene_id"))
ordered = res.sort_values("pvalue")
print(ordered[["baseMean", "log2FoldChange", "pvalue", "padj", "symbol", "entrez"]].head(6))
print(f"named: {res['symbol'].notna().sum()} of {len(res)}")
res[["symbol", "entrez"]].rename_axis("gene").reset_index().to_csv("names.csv", index=False)

# Save the results.
# The 100 genes with the smallest p-values, as a CSV file a spreadsheet opens.
ordered.head(100).rename_axis("gene").reset_index().rename(columns={
    "baseMean": "base_mean", "log2FoldChange": "log2fc", "lfcSE": "se"})[
    ["gene", "base_mean", "log2fc", "se", "stat", "pvalue", "padj", "symbol", "entrez"]].to_csv("results.csv", index=False)

# Plot the changes along the genome.
# The shrunken changes, for the genes that overlap 1 million bases on either side of the top
# gene; each is named by its symbol unless it has none or another gene here has it already.
stats.lfc_shrink(coeff="dex[T.trt]")
shrunk = stats.results_df
top = ranges.loc[top_gene]
window = (top["chrom"], top["start"] - 1_000_000, top["end"] + 1_000_000)
print(f"window: {window[0]}:{window[1]}-{window[2]}")
inside = ranges[(ranges["chrom"] == window[0]) & (ranges["start"] <= window[2]) & (ranges["end"] >= window[1])]
nearby = inside.copy()
nearby["log2fc"] = shrunk.loc[inside.index, "log2FoldChange"]
nearby["padj"] = res.loc[inside.index, "padj"]
symbols = res.loc[inside.index, "symbol"]
nearby["group"] = np.where(symbols.isna() | symbols.duplicated(), inside.index, symbols)
nearby["status"] = np.where(nearby["padj"].fillna(1) < 0.05, "sig", "notsig")
print(nearby[["start", "end", "strand", "log2fc", "group", "status"]])
nearby.rename_axis("gene").reset_index().to_csv("window.csv", index=False)

# Gviz's three tracks: the genome axis, the changes as bars from 0, and the genes as arrows
# in rows, pink when padj < 0.05, each named on its left.
left, right = nearby["start"].min(), nearby["end"].max()
span = right - left
fig = plt.figure(figsize=(7, 7))
axis_ax = fig.add_axes([0.09, 0.91, 0.89, 0.07])
data_ax = fig.add_axes([0.09, 0.27, 0.89, 0.63])
gene_ax = fig.add_axes([0.09, 0.01, 0.89, 0.25])
for ax in (axis_ax, data_ax, gene_ax):
    ax.set_xlim(left - 0.08 * span, right + 0.01 * span)
axis_ax.axhline(0, color="darkgrey", linewidth=1.5)
# About ten ticks, at 1, 2 or 5 times a power of ten.
step = min((m * 10 ** e for e in range(9) for m in (1, 2, 5)), key=lambda s: abs(span / s - 10))
ticks = np.arange(np.ceil(left / step) * step, right, step)
for i, tick in enumerate(ticks):
    up = 1 if i % 2 == 0 else -1
    axis_ax.plot([tick, tick], [0, 0.35 * up], color="darkgrey", linewidth=1.5)
    axis_ax.text(tick, 0.5 * up, f"{tick / 1e6:g} mb", ha="center", va="bottom" if up > 0 else "top",
                 color="grey", fontsize=7)
axis_ax.set_ylim(-1.2, 1.2)
axis_ax.axis("off")
middle = (nearby["start"] + nearby["end"]) / 2
data_ax.vlines(middle, 0, nearby["log2fc"], color="#0072B2", linewidth=0.75)
data_ax.axhline(0, color="#0072B2", linewidth=0.75)
data_ax.set_ylim(min(0, nearby["log2fc"].min()), nearby["log2fc"].max() * 1.03)
data_ax.set_ylabel("log2 fold change")
data_ax.set_xticks([])
gene_ax.set_xticks([])
gene_ax.set_yticks([])
rows = []
for gene, g in nearby.sort_values("start").iterrows():
    row = next((r for r, end in enumerate(rows) if end < g["start"]), len(rows))
    rows[row:row + 1] = [g["end"] + 0.06 * span]
    y = -row
    head = min(0.4 * (g["end"] - g["start"]), 0.045 * span)
    body = (g["start"], g["end"] - head) if g["strand"] == "+" else (g["start"] + head, g["end"])
    tip = g["end"] if g["strand"] == "+" else g["start"]
    base = body[1] if g["strand"] == "+" else body[0]
    shape = [(body[0], y - 0.25), (base, y - 0.25), (base, y - 0.37), (tip, y), (base, y + 0.37),
             (base, y + 0.25), (body[0], y + 0.25)] if g["strand"] == "+" else \
            [(body[1], y - 0.25), (base, y - 0.25), (base, y - 0.37), (tip, y), (base, y + 0.37),
             (base, y + 0.25), (body[1], y + 0.25)]
    colour = "hotpink" if g["status"] == "sig" else "#BEBEBE"  # R's grey
    gene_ax.add_patch(Polygon(shape, closed=True, facecolor=colour, edgecolor="darkgrey", linewidth=0.75))
    gene_ax.text(g["start"] - 0.01 * span, y, g["group"], ha="right", va="center", color="grey",
                 fontsize=7, fontweight="bold")
gene_ax.set_ylim(-len(rows) + 0.4, 0.6)
gene_ax.set_ylabel("gene ranges")
fig.savefig("tracks.svg", format="svg")
plt.close(fig)
print("saved names.csv, results.csv, window.csv and tracks.svg")
