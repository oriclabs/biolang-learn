# The rnaseqGene workflow's "Preparing quantification input to DESeq2", as its authors wrote it,
# reading the files from data/ rather than from the installed airway package, and writing the
# numbers and tables the other programs print and write.
suppressPackageStartupMessages({
  library("tximeta")
  library("SummarizedExperiment")
})

# Find the files.
# Salmon writes one folder per sample; tximeta reads quant.sf and, beside it,
# aux_info/meta_info.json, which names the index the reads were quantified against.
quants <- file.path(tempdir(), "quants")
for (run in c("SRR1039508", "SRR1039509")) {
  dir.create(file.path(quants, run, "aux_info"), recursive = TRUE, showWarnings = FALSE)
  file.copy(file.path("data", paste0(run, "_quant.sf.gz")), file.path(quants, run, "quant.sf.gz"), overwrite = TRUE)
  file.copy(file.path("data", paste0(run, "_meta_info.json")), file.path(quants, run, "aux_info", "meta_info.json"), overwrite = TRUE)
}
coldata <- read.csv("data/sample_table.csv", row.names = 1, stringsAsFactors = FALSE)
cat(sprintf("samples %d x %d columns\n", nrow(coldata), ncol(coldata)))
print(coldata[, c("cell", "dex", "Run")])
coldata <- coldata[1:2, ]
coldata$names <- coldata$Run
coldata$files <- file.path(quants, coldata$names, "quant.sf.gz")
cat(sprintf("there: %s\n", paste(tolower(file.exists(coldata$files)), collapse = " ")))

# Read the transcripts.
se <- tximeta(coldata)
cat(sprintf("transcripts %d x %d samples\n", nrow(se), ncol(se)))
cat(sprintf("first: %s\n", paste(head(rownames(se)), collapse = " ")))

# Find each transcript's gene.
# tximeta recognised the index from meta_info.json and fetched GENCODE 29: each transcript's
# gene is in the transcripts' metadata.
tx2gene <- rowRanges(se)$gene_id
cat(sprintf("transcripts without a gene: %d\n", sum(lengths(tx2gene) == 0)))

# Add them up per gene.
gse <- summarizeToGene(se)
cat(sprintf("genes %d x %d samples\n", nrow(gse), ncol(gse)))
cat(sprintf("first: %s\n", paste(head(rownames(gse)), collapse = " ")))
print(head(assay(gse, "counts"), 3))
cat(sprintf("reads per sample: %s\n", paste(round(colSums(assay(gse, "counts"))), collapse = " ")))
# Where each gene lies.
# Each gene spans its transcripts, from the first start to the last end.
ranges <- rowRanges(gse)
print(head(ranges, 3))
genes <- data.frame(gene = rownames(gse), check.names = FALSE)
for (run in colnames(gse)) {
  genes[[paste0("counts_", run)]] <- assay(gse, "counts")[, run]
  genes[[paste0("abundance_", run)]] <- assay(gse, "abundance")[, run]
  genes[[paste0("length_", run)]] <- assay(gse, "length")[, run]
}
genes$seqnames <- as.character(seqnames(ranges))
genes$start <- start(ranges)
genes$end <- end(ranges)
genes$strand <- as.character(strand(ranges))
write.csv(genes, "genes_two_samples.csv", row.names = FALSE)

# The whole experiment.
# The airway package keeps all eight samples, summarized the same way, as gse.
load("data/gse.rda")
cat(sprintf("gse: %d genes x %d samples, assays %s\n", nrow(gse), ncol(gse), paste(assayNames(gse), collapse = " ")))
print(head(assay(gse), 3))
print(colSums(assay(gse)))
# The parts of a SummarizedExperiment.
print(rowRanges(gse))
print(seqinfo(rowRanges(gse)))
print(colData(gse))
samples <- data.frame(sample = colnames(gse), donor = as.character(gse$donor),
                      condition = as.character(gse$condition), reads = colSums(assay(gse)))
write.csv(samples, "samples.csv", row.names = FALSE)
ranges <- rowRanges(gse)
write.csv(data.frame(gene = names(ranges), seqnames = as.character(seqnames(ranges)), start = start(ranges),
                     end = end(ranges), strand = as.character(strand(ranges))), "gene_ranges.csv", row.names = FALSE)
cat("saved genes_two_samples.csv, samples.csv and gene_ranges.csv\n")
