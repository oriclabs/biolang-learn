# The same analysis with DESeq2 and DEGreport. Adapted from the course: lesson 08a of
# "Introduction to DGE", by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the study's own counts from GEO instead of the course's Salmon files, whose link no
# longer works, so the genes have their symbols from the start; set.seed(1) before the plot
# that spreads points at random, so it repeats; the saved tables.
suppressPackageStartupMessages({
  library(DESeq2)
  library(DEGreport)
  library(ggplot2)
})

data <- read.table("data/GSE50499_GEO_Ceman_counts.txt.gz", header = TRUE, row.names = 1)
meta <- data.frame(sampletype = factor(c("knockdown", "knockdown", rep("overexpression", 3), rep("control", 3)),
                                       levels = c("control", "knockdown", "overexpression")), row.names = colnames(data))
dds <- DESeqDataSetFromMatrix(countData = data, colData = meta, design = ~ sampletype)

# Test all three groups at once.
dds_lrt <- DESeq(dds, test = "LRT", reduced = ~ 1, quiet = TRUE)
res_LRT <- results(dds_lrt)
sigLRT <- rownames(res_LRT)[which(res_LRT$padj < 0.05)]
cat("change in some group:", length(sigLRT), "genes\n")

# Compare with the two pairwise tests.
dds <- DESeq(dds, quiet = TRUE)
sig <- function(level) { r <- results(dds, contrast = c("sampletype", level, "control"), alpha = 0.05); rownames(r)[which(r$padj < 0.05)] }
sigOE <- sig("overexpression")
sigKD <- sig("knockdown")
cat("overexpression:", length(sigOE), "genes,", sum(sigOE %in% sigLRT), "of them in the list\n")
cat("knockdown:", length(sigKD), "genes,", sum(sigKD %in% sigLRT), "of them in the list\n")

# Take the levels of the 1000 surest genes.
rld_mat <- assay(rlog(dds, blind = TRUE))
genes <- rownames(res_LRT)[order(res_LRT$padj)][1:1000]
cluster_rlog <- rld_mat[genes, ]

# Group the genes by the shape of their change.
set.seed(1)
clusters <- suppressWarnings(suppressMessages(degPatterns(cluster_rlog, metadata = meta, time = "sampletype", col = NULL, plot = FALSE)))
cat("cut at", sprintf("%.4f", clusters$hr$dc), "\n")
print(table(clusters$df$cluster))

# Plot each group.
ggsave("patterns.png", clusters$plot, width = 8, height = 6, dpi = 100)

# Save the results.
found <- data.frame(gene = rownames(res_LRT), stat = res_LRT$stat, pvalue = res_LRT$pvalue, padj = res_LRT$padj)
write.csv(found[!is.na(found$pvalue), ], "any.csv", row.names = FALSE)
means <- sapply(levels(meta$sampletype), function(g) rowMeans(cluster_rlog[, meta$sampletype == g]))
write.csv(data.frame(gene = genes, means, group = clusters$df$cluster[match(make.names(genes), clusters$df$genes)]), "patterns.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(data), dispersion = dispersions(dds)), "dispersions.csv", row.names = FALSE)
cat("saved any.csv, patterns.csv and the plot\n")
