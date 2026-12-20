# The rnaseqGene workflow's "The DESeqDataSet object, sample information and the design
# formula", as its authors wrote it, loading gse from data/ rather than from the installed
# airway package, and writing the tables the other programs write.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("magrittr")
})

# Look at the samples.
load("data/gse.rda")
cat(sprintf("sample columns: %s\n", paste(sort(names(colData(gse))), collapse = " ")))
gse$donor
gse$condition

# Rename the columns.
gse$cell <- gse$donor
gse$dex <- gse$condition

# Rename the levels.
levels(gse$dex)
# when renaming levels, the order must be preserved!
levels(gse$dex) <- c("untrt", "trt")

# Choose the reference level.
gse$dex %<>% relevel("untrt")
gse$dex

# Count the reads.
round( colSums(assay(gse)) / 1e6, 1 )

# Make the DESeqDataSet.
dds <- DESeqDataSet(gse, design = ~ cell + dex)
cat(sprintf("dds: %d genes x %d samples, design ~ cell + dex\n", nrow(dds), ncol(dds)))
design <- model.matrix(design(dds), colData(dds))
cat(sprintf("coefficients [%s]\n", paste(colnames(design), collapse = ", ")))
print(design)
write.csv(data.frame(sample = colnames(dds), cell = as.character(dds$cell), dex = as.character(dds$dex)),
          "samples.csv", row.names = FALSE)
write.csv(data.frame(sample = rownames(design), design, check.names = FALSE), "design.csv", row.names = FALSE)

# Start from a count matrix.
countdata <- round(assays(gse)[["counts"]])
head(countdata, 3)
coldata <- colData(gse)
cat(sprintf("columns match the samples: %s\n", tolower(all(colnames(countdata) == rownames(coldata)))))
ddsMat <- DESeqDataSetFromMatrix(countData = countdata,
                                 colData = coldata,
                                 design = ~ cell + dex)
cat(sprintf("the same counts: %s\n", tolower(identical(counts(ddsMat), counts(dds)))))
cat(sprintf("whole reads: %s\n", paste(colnames(dds), colSums(counts(dds)), collapse = ", ")))
