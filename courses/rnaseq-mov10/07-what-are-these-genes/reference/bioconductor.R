# The same lookups with Bioconductor. The steps are adapted from the course: its lesson on genomic
# annotations in "Introduction to DGE", by the Harvard Chan Bioinformatics Core (CC BY 4.0).
# Changed: the counts have symbols, not Ensembl identifiers, so the lookup goes the other way;
# rtracklayer reads Ensembl's own files, where the course asks AnnotationHub, whose newest
# release changes; the alternative sequences are left out before the first identifier is kept.
suppressPackageStartupMessages({
  library(rtracklayer)
  library(dplyr)
})

counts <- read.delim("data/GSE50499_GEO_Ceman_counts.txt.gz")
ours <- counts$ID
reads <- data.frame(gene = ours, reads = rowSums(counts[, -1]))
cat("counts:", length(ours), "genes\n")

# Read the annotation of the same genome.
lines <- import("data/Homo_sapiens.GRCh37.75.gtf.gz", format = "gtf", feature.type = c("gene", "transcript"),
                colnames = c("type", "gene_id", "gene_name", "gene_biotype", "transcript_id"))
lines <- data.frame(type = as.character(lines$type), gene = lines$gene_name, ensembl = lines$gene_id,
                    chrom = as.character(seqnames(lines)), biotype = lines$gene_biotype, transcript = lines$transcript_id)
genes <- lines %>% filter(type == "gene") %>% select(gene, ensembl, chrom, biotype)
cat("annotation:", nrow(genes), "genes with", n_distinct(genes$gene), "names\n")

# Look up our genes.
found <- genes %>% filter(gene %in% ours)
lost <- ours[!ours %in% found$gene]
cat("found by name:", n_distinct(found$gene), "genes, not found:", length(lost), "\n")
cat("the first of those:", paste(head(lost, 8), collapse = ", "), "\n")
lost_reads <- reads %>% filter(gene %in% lost)
cat("their share of all reads:", sprintf("%.1f%%", 100 * sum(lost_reads$reads) / sum(reads$reads)), "\n")

# Give each gene one identifier.
cat("with several identifiers:", sum(table(found$gene) > 1), "genes\n")
on_genome <- found %>% filter(chrom %in% c(1:22, "X", "Y", "MT"))
cat("  still several without the alternative sequences:", sum(table(on_genome$gene) > 1), "\n")
one_each <- on_genome[!duplicated(on_genome$gene), ]
cat("one identifier each:", nrow(one_each), "genes\n")

# See what kinds of gene they are.
kinds <- one_each %>% count(biotype, sort = TRUE, name = "count")
print(head(kinds, 5))

# Add the Entrez identifiers.
entrez <- read.delim("data/Homo_sapiens.GRCh38.115.entrez.tsv.gz", colClasses = "character") %>%
  filter(db_name == "EntrezGene") %>% distinct(ensembl = gene_stable_id, entrez = xref)
cat("with several Entrez identifiers:", sum(one_each$ensembl %in% entrez$ensembl[duplicated(entrez$ensembl)]), "genes\n")
annotated <- one_each %>% left_join(entrez[!duplicated(entrez$ensembl), ], by = "ensembl")
without <- annotated %>% filter(is.na(entrez))
cat("without one:", nrow(without), "genes,", sum(without$biotype == "protein_coding"), "of them protein-coding\n")
cat("Entrez identifiers that two or more of our genes share:", sum(table(annotated$entrez) > 1), "\n")
print(annotated %>% filter(gene %in% c("MOV10", "TXNIP", "NEAT1", "H1F0")) %>% arrange(gene))

# List the transcripts of each gene.
transcripts <- lines %>% filter(type == "transcript", ensembl %in% annotated$ensembl) %>% select(transcript, ensembl, gene)
cat("transcripts of these genes:", nrow(transcripts), ",", sum(transcripts$gene == "MOV10"), "of them of MOV10\n")

# Save the results.
write.csv(annotated, "annotated.csv", row.names = FALSE, na = "")
write.csv(kinds, "biotypes.csv", row.names = FALSE)
write.csv(transcripts, "tx2gene.csv", row.names = FALSE)
write.csv(lost_reads, "not_found.csv", row.names = FALSE)
cat("saved annotated.csv, biotypes.csv, tx2gene.csv and not_found.csv\n")
