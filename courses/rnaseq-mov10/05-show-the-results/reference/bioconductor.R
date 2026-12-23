# The same plots with DESeq2, ggplot2 and pheatmap. Adapted from the course: lesson 06 of
# "Introduction to DGE" and its page on the top 20 genes, by the Harvard Chan Bioinformatics
# Core (CC BY 4.0).
# Changed: the study's own counts from GEO instead of the course's Salmon files, whose link no
# longer works, so the genes have their symbols from the start; set.seed(1) before the plots
# that spread points at random, so they repeat; the saved tables.
suppressPackageStartupMessages({
  library(DESeq2); library(dplyr); library(tidyr); library(tibble)
  library(ggplot2); library(ggrepel); library(pheatmap); library(RColorBrewer)
})

data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
meta <- data.frame(sampletype, row.names = colnames(data))

## Get the changes and the normalized counts.
dds <- DESeq(DESeqDataSetFromMatrix(data, colData = meta, design = ~ sampletype), quiet = TRUE)
res <- results(dds, contrast = c("sampletype", "overexpression", "control"), alpha = 0.05)
res_tableOE <- lfcShrink(dds, coef = "sampletype_overexpression_vs_control", res = res, type = "apeglm", quiet = TRUE)
res_tableOE_tb <- res_tableOE %>% data.frame() %>% rownames_to_column(var = "gene") %>% as_tibble()
sigOE <- res_tableOE_tb %>% filter(padj < 0.05 & abs(log2FoldChange) > 0.58)
cat(sprintf("change by half or more: %d genes\n", nrow(sigOE)))
mov10_meta <- meta %>% rownames_to_column(var = "samplename") %>% as_tibble()
normalized_counts <- counts(dds, normalized = TRUE) %>% data.frame(check.names = FALSE) %>%
  rownames_to_column(var = "gene") %>% as_tibble()

## Plot one gene.
set.seed(1)
svg("one_gene.svg", width = 6, height = 6); plotCounts(dds, gene = "MOV10", intgroup = "sampletype"); invisible(dev.off())
d <- plotCounts(dds, gene = "MOV10", intgroup = "sampletype", returnData = TRUE)
cat(sprintf("%s %.1f\n", rownames(d), d$count), sep = "")
svg("one_gene_named.svg", width = 7, height = 5)
print(ggplot(d, aes(x = sampletype, y = count, color = sampletype)) +
  geom_point(position = position_jitter(w = 0.1, h = 0, seed = 1)) +
  geom_text_repel(aes(label = rownames(d)), position = position_jitter(w = 0.1, h = 0, seed = 1), seed = 1) +
  theme_bw() + ggtitle("MOV10") + theme(plot.title = element_text(hjust = 0.5)))
invisible(dev.off())

## Plot the 20 surest genes.
top20_sigOE_genes <- res_tableOE_tb %>% arrange(padj) %>% pull(gene) %>% head(n = 20)
top20_sigOE_norm <- normalized_counts %>% filter(gene %in% top20_sigOE_genes)
gathered_top20_sigOE <- top20_sigOE_norm %>%
  gather(colnames(top20_sigOE_norm)[2:9], key = "samplename", value = "normalized_counts")
gathered_top20_sigOE <- inner_join(mov10_meta, gathered_top20_sigOE, by = "samplename")
svg("top_20.svg", width = 7, height = 5)
print(ggplot(gathered_top20_sigOE) +
  geom_point(aes(x = gene, y = normalized_counts, color = sampletype)) +
  scale_y_log10() + xlab("Genes") + ylab("log10 Normalized Counts") +
  ggtitle("Top 20 Significant DE Genes") + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(plot.title = element_text(hjust = 0.5)))
invisible(dev.off())

## Draw every gene that changes as a heatmap.
norm_OEsig <- normalized_counts[, c("gene", "OE.1", "OE.2", "OE.3", "IR.1", "IR.2", "IR.3")] %>%
  filter(gene %in% sigOE$gene) %>% column_to_rownames("gene")
heat_colors <- brewer.pal(6, "YlOrRd")
png("heatmap.png", width = 6, height = 7, units = "in", res = 144)
drawn <- pheatmap(norm_OEsig, color = heat_colors, cluster_rows = TRUE, show_rownames = FALSE, annotation = meta,
                  border_color = NA, fontsize = 10, scale = "row", fontsize_row = 10)
invisible(dev.off())
cat("columns:", colnames(norm_OEsig)[drawn$tree_col$order], "\n")

## Draw a volcano plot.
res_tableOE_tb <- res_tableOE_tb %>% mutate(threshold_OE = padj < 0.05 & abs(log2FoldChange) >= 0.58)
png("volcano.png", width = 6, height = 6, units = "in", res = 144)
suppressWarnings(print(ggplot(res_tableOE_tb) +
  geom_point(aes(x = log2FoldChange, y = -log10(padj), colour = threshold_OE)) +
  ggtitle("Mov10 overexpression") + xlab("log2 fold change") + ylab("-log10 adjusted p-value") +
  theme(legend.position = "none", plot.title = element_text(size = rel(1.5), hjust = 0.5),
        axis.title = element_text(size = rel(1.25)))))
invisible(dev.off())

## Name the ten surest genes.
res_tableOE_tb <- res_tableOE_tb %>% mutate(genelabels = "") %>% arrange(padj)
res_tableOE_tb$genelabels[1:10] <- as.character(res_tableOE_tb$gene[1:10])
cat("surest:", res_tableOE_tb$gene[1:10], "\n")
png("volcano_named.png", width = 6, height = 6, units = "in", res = 144)
suppressWarnings(print(ggplot(res_tableOE_tb, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(colour = threshold_OE)) + geom_text_repel(aes(label = genelabels), seed = 1, max.overlaps = Inf) +
  ggtitle("Mov10 overexpression") + xlab("log2 fold change") + ylab("-log10 adjusted p-value") +
  theme(legend.position = "none", plot.title = element_text(size = rel(1.5), hjust = 0.5),
        axis.title = element_text(size = rel(1.25)))))
invisible(dev.off())

## Save the results.
write.csv(data.frame(sample = rownames(d), group = d$sampletype, count = d$count), "one_gene.csv", row.names = FALSE)
write.csv(top20_sigOE_norm, "top_20.csv", row.names = FALSE)
z <- t(scale(t(as.matrix(norm_OEsig))))
write.csv(data.frame(gene = rownames(z), z, check.names = FALSE), "heatmap.csv", row.names = FALSE)
volcano <- res_tableOE_tb[match(rownames(data), res_tableOE_tb$gene), ] %>% filter(!is.na(padj))
write.csv(data.frame(gene = volcano$gene, shrunk = volcano$log2FoldChange, padj = volcano$padj,
                     changes = ifelse(volcano$threshold_OE, "yes", "no")), "volcano.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(dds), dispersion = dispersions(dds)), "dispersions.csv", row.names = FALSE)
cat("saved one_gene.csv, top_20.csv, heatmap.csv, volcano.csv and the plots\n")
