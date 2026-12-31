# The lesson in R, written by us: the packages of the workshop, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressMessages({
  library(limma)
  library(edgeR)
  library(DESeq2)
  library(gplots)
  library(ggplot2)
})
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The counts of featureCounts: a column for the gene, five that describe it, and one for each sample.
raw <- read.table("data/yeast_counts_all_chr.txt", sep = "\t", header = TRUE)
names <- c("WT1", "WT2", "WT3", "MT1", "MT2", "MT3")
group <- c("WT", "WT", "WT", "MT", "MT", "MT")
counts <- setNames(raw[, 7:12], names)
rownames(counts) <- raw$Geneid
design <- model.matrix(~group)

# What does DESeq2's model say?
dds <- DESeq(DESeqDataSetFromMatrix(as.matrix(counts), data.frame(group = factor(group)), ~group), quiet = TRUE)
res <- results(dds)
print(head(res))
summary(res)
r <- data.frame(gene = rownames(res), base_mean = res$baseMean, log2fc = res$log2FoldChange, se = res$lfcSE, stat = res$stat, pvalue = res$pvalue, padj = res$padj)
write.csv(r[1:100, ], "deseq2.csv", row.names = FALSE, na = "")

# How strict is the adjustment?
r <- r[!is.na(r$padj), ]
holm <- sum(p.adjust(r$pvalue, "holm") <= 0.01)
deseq_genes <- r$gene[r$padj <= 0.05]
print(c(length(deseq_genes), holm))

# What does edgeR's model say?
dge <- calcNormFactors(DGEList(counts = counts))
e <- topTags(glmQLFTest(glmQLFit(dge, design), coef = 2), n = Inf, sort.by = "none")$table
edger_genes <- rownames(e)[e$FDR <= 0.05]
print(length(edger_genes))
some <- e[rowSums(counts) > 0, ][1:100, ]
write.csv(data.frame(gene = rownames(some), log2fc = some$logFC, log2_cpm = some$logCPM), "edger.csv", row.names = FALSE)
# The exact test of the workshop.
y <- estimateTagwiseDisp(estimateCommonDisp(calcNormFactors(DGEList(counts = counts, group = group))))
print(sum(topTags(exactTest(y), n = Inf)$table$FDR <= 0.05))

# Do two of them agree?
picture <- function(sets, file) {
  svg(file, width = 4.4, height = 4)
  venn(sets)
  invisible(dev.off())
}
picture(list(edgeR = edger_genes, DESeq2 = deseq_genes), "two.svg")

# Do all three?
tt <- topTable(eBayes(lmFit(voom(dge, design, span = 0.5, adaptive.span = FALSE), design)), coef = 2, n = Inf, sort.by = "none")
limma_genes <- rownames(tt)[tt$adj.P.Val <= 0.05]
picture(list(edgeR = edger_genes, DESeq2 = deseq_genes, limma = limma_genes), "three.svg")
methods <- data.frame(
  what = c("DESeq2: adjusted p up to 0.05", "DESeq2: Holm, up to 0.01", "DESeq2: higher in the wild type, 0.1", "DESeq2: lower in the wild type, 0.1"),
  genes = c(length(deseq_genes), holm, sum(r$padj < 0.1 & r$log2fc > 0), sum(r$padj < 0.1 & r$log2fc < 0))
)
print(methods)
write.csv(methods, "methods.csv", row.names = FALSE)
in_all <- Reduce(intersect, list(edger_genes, deseq_genes, limma_genes))
write.csv(data.frame(what = c("edgeR: adjusted p up to 0.05", "limma: adjusted p up to 0.05", "in all three"), genes = c(length(edger_genes), length(limma_genes), length(in_all))), "agree.csv", row.names = FALSE)
draw(ggplot(data.frame(x = res$log2FoldChange, y = tt$logFC)[!is.na(res$log2FoldChange), ], aes(x, y)) + geom_point(size = 0.4, alpha = 0.4) + geom_abline(colour = "red") + labs(x = "log2 fold change, DESeq2", y = "log2 fold change, limma"), "changes.svg")

# Why do some digits differ from the workshop?
print(head(r[, c("gene", "se", "padj")]))

# Are these the numbers of the workshop?
# The workshop's own R code gave the printed numbers; the BioLang program compares with them.
