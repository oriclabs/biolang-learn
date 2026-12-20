# The rnaseqGene workflow's "Plotting results", as its authors wrote it, loading gse from data/
# rather than from the installed airway package, each plot saved at the workflow's size, and
# writing the tables the other programs write.
# Changed: plotCounts spreads the points sideways at random, so set.seed(1) comes first and the
# plot repeats.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("magrittr")
  library("ggplot2")
  library("ggbeeswarm")
  library("apeglm")
  library("genefilter")
  library("pheatmap")
})
save <- function(plot, file, width = 5, height = 5) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
drawn <- function(file, draw, width = 5, height = 5) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 144)
  else svg(file, width = width, height = height)
  draw()
  invisible(dev.off())
}

# The DESeqDataSet and results of the last lesson, and its VST.
load("data/gse.rda")
gse$cell <- gse$donor
gse$dex <- gse$condition
levels(gse$dex) <- c("untrt", "trt")
gse$dex %<>% relevel("untrt")
dds <- DESeqDataSet(gse, design = ~ cell + dex)
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep,]
dds <- DESeq(dds)
res <- results(dds, contrast=c("dex","trt","untrt"))
resLFC1 <- results(dds, lfcThreshold=1)
vsd <- vst(dds, blind = FALSE)

# Plot the counts of one gene.
set.seed(1)
topGene <- rownames(res)[which.min(res$padj)]
cat(sprintf("top gene: %s\n", topGene))
drawn("counts.svg", function() plotCounts(dds, gene = topGene, intgroup=c("dex")))
geneCounts <- plotCounts(dds, gene = topGene, intgroup = c("dex","cell"),
                         returnData = TRUE)
write.csv(data.frame(sample = rownames(geneCounts), dex = geneCounts$dex, cell = geneCounts$cell,
                     count = geneCounts$count), "counts.csv", row.names = FALSE)
save(ggplot(geneCounts, aes(x = dex, y = count, color = cell)) +
  scale_y_log10() +  geom_beeswarm(cex = 3), "counts_beeswarm.svg", 4, 3)
save(ggplot(geneCounts, aes(x = dex, y = count, color = cell, group = cell)) +
  scale_y_log10() + geom_point(size = 3) + geom_line(), "counts_lines.svg", 4, 3)

# Shrink the fold changes, and draw the MA-plot.
resultsNames(dds)
res <- lfcShrink(dds, coef="dex_trt_vs_untrt", type="apeglm")
write.csv(data.frame(gene = rownames(res), base_mean = res$baseMean, log2fc = res$log2FoldChange,
                     se = res$lfcSE, pvalue = res$pvalue, padj = res$padj),
          "shrunken.csv", row.names = FALSE, na = "")
drawn("ma_shrunken.png", function() plotMA(res, ylim = c(-5, 5)))
res.noshr <- results(dds, name="dex_trt_vs_untrt")
drawn("ma.png", function() plotMA(res.noshr, ylim = c(-5, 5)))

# Label one gene on the plot.
drawn("ma_labelled.png", function() {
  plotMA(res, ylim = c(-5,5))
  topGene <- rownames(res)[which.min(res$padj)]
  with(res[topGene, ], {
    points(baseMean, log2FoldChange, col="dodgerblue", cex=2, lwd=2)
    text(baseMean, log2FoldChange, topGene, pos=2, col="dodgerblue")
  })
})

# Draw the histogram of p-values.
drawn("pvalues.svg", function() hist(res$pvalue[res$baseMean > 1], breaks = 0:20/20,
     col = "grey50", border = "white"))
counted <- hist(res$pvalue[res$baseMean > 1], breaks = 0:20/20, plot = FALSE)
write.csv(data.frame(from = head(counted$breaks, -1), to = counted$breaks[-1], genes = counted$counts),
          "pvalues.csv", row.names = FALSE)

# Cluster the most variable genes.
topVarGenes <- head(order(rowVars(assay(vsd)), decreasing = TRUE), 20)
mat  <- assay(vsd)[ topVarGenes, ]
mat  <- mat - rowMeans(mat)
anno <- as.data.frame(colData(vsd)[, c("cell","dex")])
drawn("genes_heatmap.svg", function() print(pheatmap(mat, annotation_col = anno, silent = TRUE)))
write.csv(data.frame(gene = rownames(mat), mat, check.names = FALSE), "top_variable.csv", row.names = FALSE)

# See why low counts are filtered.
qs <- c(0, quantile(resLFC1$baseMean[resLFC1$baseMean > 0], 0:6/6))
bins <- cut(resLFC1$baseMean, qs)
levels(bins) <- paste0("~", round(signif((qs[-1] + qs[-length(qs)])/2, 2)))
fractionSig <- tapply(resLFC1$pvalue, bins, function(p)
                          mean(p < .05, na.rm = TRUE))
drawn("filtering.svg", function() barplot(fractionSig, xlab = "mean normalized count",
                     ylab = "fraction of small p values"), 6, 5)
write.csv(data.frame(bin = names(fractionSig), fraction = as.vector(fractionSig)), "filtering.csv", row.names = FALSE)
print(fractionSig)
