# The rnaseqGene workflow's "Differential expression analysis", as its authors wrote it,
# loading gse from data/ rather than from the installed airway package, and writing the
# tables the other programs write.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("magrittr")
})
table_of <- function(res, file) {
  write.csv(data.frame(gene = rownames(res), base_mean = res$baseMean, log2fc = res$log2FoldChange,
                       se = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj),
            file, row.names = FALSE, na = "")
}
counted <- function(name, x) cat(sprintf("%s: %d TRUE, %d FALSE\n", name, sum(x, na.rm = TRUE), sum(!x, na.rm = TRUE)))

# The DESeqDataSet of the earlier lessons, with the genes that have enough reads.
load("data/gse.rda")
gse$cell <- gse$donor
gse$dex <- gse$condition
levels(gse$dex) <- c("untrt", "trt")
gse$dex %<>% relevel("untrt")
dds <- DESeqDataSet(gse, design = ~ cell + dex)
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep,]
cat(sprintf("genes: %d\n", nrow(dds)))

# Run the differential expression pipeline.
dds <- DESeq(dds)

# Build the results table.
res <- results(dds)
res
res <- results(dds, contrast=c("dex","trt","untrt"))
mcols(res, use.names = TRUE)
summary(res)
table_of(res, "results.csv")

# Lower the false discovery rate.
res.05 <- results(dds, alpha = 0.05)
table(res.05$padj < 0.05)
counted("padj < 0.05 with alpha 0.05", res.05$padj < 0.05)

# Raise the fold change threshold.
resLFC1 <- results(dds, lfcThreshold=1)
table(resLFC1$padj < 0.1)
counted("padj < 0.1 with lfcThreshold 1", resLFC1$padj < 0.1)
table_of(resLFC1, "lfc1.csv")

# Compare two cell lines.
resCell <- results(dds, contrast = c("cell", "N061011", "N61311"))
resCell
summary(resCell)
table_of(resCell, "cell.csv")

# Correct for multiple testing.
sum(res$pvalue < 0.05, na.rm=TRUE)
sum(!is.na(res$pvalue))
cat(sprintf("p below 0.05: %d of %d tested\n", sum(res$pvalue < 0.05, na.rm = TRUE), sum(!is.na(res$pvalue))))
sum(res$padj < 0.1, na.rm=TRUE)
cat(sprintf("padj below 0.1: %d\n", sum(res$padj < 0.1, na.rm = TRUE)))

# Find the strongest changes.
resSig <- subset(res, padj < 0.1)
head(resSig[ order(resSig$log2FoldChange), ])
head(resSig[ order(resSig$log2FoldChange, decreasing = TRUE), ])
down <- head(resSig[order(resSig$log2FoldChange), ])
up <- head(resSig[order(resSig$log2FoldChange, decreasing = TRUE), ])
strongest <- rbind(down, up)
write.csv(data.frame(gene = rownames(strongest), direction = rep(c("down", "up"), each = 6),
                     base_mean = strongest$baseMean, log2fc = strongest$log2FoldChange,
                     padj = strongest$padj),
          "strongest.csv", row.names = FALSE)
