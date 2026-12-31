"""The lesson in pandas, pydeseq2, written by us. Run from the lesson's folder, with data/ beside it."""
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from statsmodels.stats.multitest import multipletests



# The counts of featureCounts: a column for the gene, five that describe it, and one for each sample.
raw = pd.read_csv("data/yeast_counts_all_chr.txt", sep="\t", comment="#", index_col="Geneid")
names = ["WT1", "WT2", "WT3", "MT1", "MT2", "MT3"]
group = ["WT", "WT", "WT", "MT", "MT", "MT"]
counts = raw.iloc[:, 5:].set_axis(names, axis=1)

# What does DESeq2's model say?
kept = counts[counts.sum(axis=1) > 0]
dds = DeseqDataSet(counts=kept.T, metadata=pd.DataFrame({"group": group}, index=names), design="~group", quiet=True)
dds.deseq2()
stats = DeseqStats(dds, contrast=["group", "WT", "MT"], quiet=True)
stats.summary()
res = stats.results_df
print(res.head(6))
up, down = ((res["padj"] < 0.1) & (res["log2FoldChange"] > 0)).sum(), ((res["padj"] < 0.1) & (res["log2FoldChange"] < 0)).sum()

# How strict is the adjustment?
holm = (multipletests(res["pvalue"], method="holm")[1] <= 0.01).sum()
print((res["padj"] <= 0.05).sum(), holm, up, down)

# What does edgeR's model say?
print("edgeR and limma are R packages; see the R program")

# Do two of them agree?

# Why do some digits differ from the workshop?

# Do all three?
pd.DataFrame({
    "what": ["DESeq2: adjusted p up to 0.05", "DESeq2: Holm, up to 0.01", "DESeq2: higher in the wild type, 0.1", "DESeq2: lower in the wild type, 0.1"],
    "genes": [(res["padj"] <= 0.05).sum(), holm, up, down],
}).to_csv("methods.csv", index=False)

# Are these the numbers of the workshop?
# The workshop's own code gave the printed numbers; the BioLang program compares with them.
