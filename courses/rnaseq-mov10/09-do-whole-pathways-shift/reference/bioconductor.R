# The same questions with clusterProfiler. Adapted from the course: the second half of its lessons
# on functional analysis in "Introduction to DGE", by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: Reactome's pathways from a fixed release of MSigDB instead of KEGG's, whose service is for
# academic users and changes weekly; the study's own counts from GEO; the saved tables.
suppressPackageStartupMessages({
  library(DESeq2); library(rtracklayer); library(dplyr); library(tibble); library(clusterProfiler); library(enrichplot)
})

# Rank every gene.
data <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz", row.names = 1, check.names = FALSE)
sampletype <- factor(c(rep("knockdown", 2), rep("overexpression", 3), rep("control", 3)),
                     levels = c("control", "knockdown", "overexpression"))
dds <- DESeq(DESeqDataSetFromMatrix(data, data.frame(sampletype, row.names = colnames(data)), ~ sampletype), quiet = TRUE)
res <- results(dds, contrast = c("sampletype", "overexpression", "control"), alpha = 0.05)
res <- lfcShrink(dds, coef = "sampletype_overexpression_vs_control", res = res, type = "apeglm", quiet = TRUE)
genes <- import("data/Homo_sapiens.GRCh37.75.gtf.gz", format = "gtf", feature.type = "gene", colnames = c("gene_id", "gene_name"))
ids <- data.frame(gene = genes$gene_name, ensembl = genes$gene_id, chrom = as.character(seqnames(genes))) %>%
  filter(chrom %in% c(1:22, "X", "Y", "MT")) %>% distinct(gene, .keep_all = TRUE)
entrez <- read.delim("data/Homo_sapiens.GRCh38.115.entrez.tsv.gz", colClasses = "character") %>%
  filter(db_name == "EntrezGene") %>% distinct(ensembl = gene_stable_id, .keep_all = TRUE) %>% select(ensembl, entrez = xref)
res_entrez <- data.frame(res) %>% rownames_to_column("gene") %>% filter(!is.na(padj)) %>%
  inner_join(ids, by = "gene") %>% inner_join(entrez, by = "ensembl")
res_entrez <- res_entrez[which(duplicated(res_entrez$entrez) == F), ]
foldchanges <- res_entrez$log2FoldChange
names(foldchanges) <- res_entrez$entrez
foldchanges <- sort(foldchanges, decreasing = TRUE)
symbol <- setNames(res_entrez$gene, res_entrez$entrez)
cat("ranked genes:", length(foldchanges), "\n")
cat("first:", paste(symbol[names(head(foldchanges, 5))], collapse = ", "), "\n")
cat("last:", paste(symbol[names(tail(foldchanges, 5))], collapse = ", "), "\n")

# Test every pathway.
gsea <- function(file) {
  set.seed(123456)
  suppressWarnings(GSEA(foldchanges, TERM2GENE = read.gmt(file), minGSSize = 20, pvalueCutoff = 1, eps = 0, verbose = FALSE))
}
gseaReactome <- gsea("data/c2.cp.reactome.v2025.1.Hs.entrez.gmt")
tested <- gseaReactome@result
sure <- filter(tested, p.adjust < 0.05)
cat("pathways tested:", nrow(tested), "\n")
cat("shifted, about:", nrow(sure), ", down", sum(sure$NES < 0), "and up", sum(sure$NES > 0), "\n")
print(head(sure[, c("ID", "setSize", "enrichmentScore", "NES", "pvalue")], 10), row.names = FALSE)

# Draw one pathway.
for (one in list(c("REACTOME_MRNA_SPLICING", "splicing.svg"), c("REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "matrix.svg"))) {
  svg(one[2], width = 8, height = 6)
  print(gseaplot(gseaReactome, geneSetID = one[1], title = one[1]))
  invisible(dev.off())
}

# Name the leading genes.
leading <- symbol[strsplit(tested["REACTOME_MRNA_SPLICING", "core_enrichment"], "/")[[1]]]
cat("splicing, leading genes:", length(leading), "\n")
# For genes that go down, clusterProfiler lists them from the middle of the ranking to its end.
cat("the first of them:", paste(head(rev(leading), 8), collapse = ", "), "\n")

# Try other gene sets.
signatures <- gsea("data/c6.all.v2025.1.Hs.entrez.gmt")@result
cat("cancer signatures tested:", nrow(signatures), "\n")
cat("shifted signatures, about:", sum(signatures$p.adjust < 0.05), "\n")

# Save the results.
save <- function(t, file) write.csv(data.frame(term = t$ID, size = t$setSize, es = t$enrichmentScore, nes = t$NES, p_value = t$pvalue,
  padj = t$p.adjust, leading = lengths(strsplit(t$core_enrichment, "/"))), file, row.names = FALSE)
save(tested, "pathways.csv")
save(signatures, "signatures.csv")
write.csv(data.frame(gene = leading, pathway = "REACTOME_MRNA_SPLICING"), "splicing_genes.csv", row.names = FALSE)
cat("saved pathways.csv, signatures.csv and splicing_genes.csv\n")
