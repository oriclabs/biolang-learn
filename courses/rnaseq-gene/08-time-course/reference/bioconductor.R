# The rnaseqGene workflow's "Time course experiments", as its authors wrote it, loading fission
# from data/ rather than from the installed fission package, saving each plot at the
# workflow's size, and writing the tables the other programs write.
# Changed: ggplot2 3.4 renamed stat_summary's fun.y to fun, so the plot uses fun.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("ggplot2")
  library("pheatmap")
})
save <- function(plot, file, width = 5, height = 5) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The coefficients under the names DESeq2's resultsNames() gives them.
coefficients <- function(m) data.frame(gene = rownames(m), m, check.names = FALSE)

# Load the time course.
load("data/fission.RData")
ddsTC <- DESeqDataSet(fission, ~ strain + minute + strain:minute)
cat("genes:", nrow(ddsTC), "samples:", ncol(ddsTC), "\n")

# Test for a strain-specific change over time.
ddsTC <- DESeq(ddsTC, test="LRT", reduced = ~ strain + minute)
resTC <- results(ddsTC)
resTC$symbol <- mcols(ddsTC)$symbol
head(resTC[order(resTC$padj),], 4)
cat("strain-specific over time:", sum(resTC$padj < 0.1, na.rm = TRUE), "\n")
write.csv(data.frame(gene = rownames(resTC), symbol = resTC$symbol, base_mean = resTC$baseMean,
                     stat = resTC$stat, pvalue = resTC$pvalue, padj = resTC$padj),
          "time_course.csv", row.names = FALSE)

# Plot the counts of the top gene over time.
fiss <- plotCounts(ddsTC, which.min(resTC$padj),
                   intgroup = c("minute","strain"), returnData = TRUE)
fiss$minute <- as.numeric(as.character(fiss$minute))
save(ggplot(fiss,
  aes(x = minute, y = count, color = strain, group = strain)) +
  geom_point() + stat_summary(fun=mean, geom="line") +
  scale_y_log10(), "fission_counts.svg", width = 6, height = 4.5)
cat("top gene:", rownames(resTC)[which.min(resTC$padj)], "\n")
write.csv(data.frame(sample = rownames(fiss), minute = fiss$minute, strain = fiss$strain,
                     count = fiss$count),
          "top_gene_counts.csv", row.names = FALSE)

# Test one time point.
resultsNames(ddsTC)
res30 <- results(ddsTC, name="strainmut.minute30", test="Wald")
res30[which.min(res30$padj),]
write.csv(data.frame(gene = rownames(res30), base_mean = res30$baseMean, log2fc = res30$log2FoldChange,
                     se = res30$lfcSE, stat = res30$stat, pvalue = res30$pvalue, padj = res30$padj),
          "minute30.csv", row.names = FALSE)

# Take every gene's log2 fold changes.
betas <- coef(ddsTC)
colnames(betas)
write.csv(coefficients(betas), "coefficients.csv", row.names = FALSE)

# Cluster the genes by their profiles.
topGenes <- head(order(resTC$padj),20)
mat <- betas[topGenes, -c(1,2)]
thr <- 3
mat[mat < -thr] <- -thr
mat[mat > thr] <- thr
svg("fission_heatmap.svg", width = 5, height = 5)
pheatmap(mat, breaks=seq(from=-thr, to=thr, length=101),
         cluster_col=FALSE)
invisible(dev.off())
write.csv(coefficients(mat), "heatmap.csv", row.names = FALSE)
