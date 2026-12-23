# The same questions with clusterProfiler and enrichplot. Adapted from the course: lesson 10 of
# "Introduction to DGE", by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the study's own counts from GEO, whose symbols are looked up in Ensembl release 75 as in
# the last lesson; the test on genes that go up and down is run, not only described; set.seed(1)
# before the networks, whose places are random; the saved tables.
suppressPackageStartupMessages({
  library(DESeq2); library(rtracklayer); library(dplyr); library(tibble)
  library(clusterProfiler); library(enrichplot); library(org.Hs.eg.db); library(ggplot2)
})

# Get the tested genes and their identifiers.
data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
dds <- DESeq(DESeqDataSetFromMatrix(data, data.frame(sampletype, row.names = colnames(data)), ~ sampletype), quiet = TRUE)
res <- results(dds, contrast = c("sampletype", "overexpression", "control"), alpha = 0.05)
res_noNAs <- data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj))
genes <- import("data/Homo_sapiens.GRCh37.75.gtf.gz", format = "gtf", feature.type = "gene", colnames = c("gene_id", "gene_name"))
ids <- data.frame(gene = genes$gene_name, ensembl = genes$gene_id, chrom = as.character(seqnames(genes))) %>%
  filter(chrom %in% c(1:22, "X", "Y", "MT")) %>% distinct(gene, .keep_all = TRUE)
res_ids <- inner_join(res_noNAs, ids, by = "gene")
sigOE <- filter(res_ids, padj < 0.05)
cat("tested genes:", nrow(res_noNAs), ", with an identifier:", nrow(res_ids), ", changed:", nrow(sigOE), "\n")

# Get the gene sets.
bp <- select(org.Hs.eg.db, keys = "BP", keytype = "ONTOLOGYALL", columns = c("GOALL", "ENSEMBL"))
bp <- distinct(bp[!is.na(bp$ENSEMBL), c("GOALL", "ENSEMBL")])
cat("processes:", n_distinct(bp$GOALL), ", genes in them:", n_distinct(bp$ENSEMBL), "\n")

# Test every process.
over <- function(genes) enrichGO(gene = genes, universe = res_ids$ensembl, keyType = "ENSEMBL", OrgDb = org.Hs.eg.db,
                                 ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
ego <- over(sigOE$ensembl)
cluster_summary <- data.frame(ego)
cat("processes tested:", nrow(ego@result), ", over-represented:", nrow(cluster_summary), "\n")
print(head(cluster_summary[, c("Description", "GeneRatio", "BgRatio", "p.adjust")], 8), row.names = FALSE)

# Test the genes that go up and those that go down.
up <- over(filter(sigOE, log2FoldChange > 0)$ensembl)
down <- over(filter(sigOE, log2FoldChange < 0)$ensembl)
cat("over-represented among the", sum(sigOE$log2FoldChange > 0), "that go up:", nrow(data.frame(up)), "\n")
cat("over-represented among the", sum(sigOE$log2FoldChange < 0), "that go down:", nrow(data.frame(down)), "\n")
cat("top of up:", paste(head(data.frame(up)$Description, 5), collapse = ", "), "\n")
cat("top of down:", paste(head(data.frame(down)$Description, 5), collapse = ", "), "\n")

# Draw the processes as dots.
svg("dotplot.svg", width = 8, height = 14); print(dotplot(ego, showCategory = 50)); invisible(dev.off())

# Draw which processes share genes.
ego <- pairwise_termsim(ego)
set.seed(1)
map <- emapplot(ego, showCategory = 50)
png("process_map.png", width = 12, height = 14, units = "in", res = 100); print(map); invisible(dev.off())
sim <- ego@termsim; sim[is.na(sim)] <- 0; sim <- pmax(sim, t(sim))
at <- which(upper.tri(sim) & sim >= 0.2, arr.ind = TRUE)
links <- data.frame(from = rownames(sim)[at[, 1]], to = colnames(sim)[at[, 2]], weight = sim[at])
cat("pairs that share genes:", nrow(links), "\n")

# Draw the genes behind the top five.
OE_foldchanges <- setNames(pmax(pmin(sigOE$log2FoldChange, 2), -2), mapIds(org.Hs.eg.db, sigOE$ensembl, "SYMBOL", "ENSEMBL"))
set.seed(1)
png("top_five_genes.png", width = 12, height = 14, units = "in", res = 100); print(cnetplot(ego, showCategory = 5, foldChange = OE_foldchanges)); invisible(dev.off())
ego2 <- ego
ego2@result <- ego@result[c(1, 3, 4, 8, 9), ]
set.seed(1)
png("chosen_genes.png", width = 12, height = 14, units = "in", res = 100); print(cnetplot(ego2, showCategory = 5, foldChange = OE_foldchanges)); invisible(dev.off())
members <- table(unlist(strsplit(cluster_summary$geneID[1:5], "/")))
cat("genes in the top five:", length(members), ", in three or more of them:", sum(members >= 3), "\n")

# Save the results.
keep <- c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count")
write.csv(cluster_summary[, keep], "processes.csv", row.names = FALSE)
write.csv(ego@result[, keep], "all_processes.csv", row.names = FALSE)
one <- rbind(data.frame(data.frame(up)[, keep], direction = rep("up", nrow(data.frame(up)))),
             data.frame(data.frame(down)[, keep], direction = rep("down", nrow(data.frame(down)))))
names(one)[6] <- "p.adjust"
write.csv(data.frame(key = paste(one$direction, one$ID), one[, -c(1, 9)], check.names = FALSE), "up_and_down.csv", row.names = FALSE)
write.csv(data.frame(pair = apply(links[, 1:2], 1, function(p) paste(sort(p, method = "radix"), collapse = " - ")), weight = links$weight),
          "links.csv", row.names = FALSE)
cat("saved processes.csv, all_processes.csv, up_and_down.csv and links.csv\n")
