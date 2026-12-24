# The same 26 reads in R.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)

# Look at the reads.
genes <- c(ACTB = "GCTATTCTCGCAGCTCACCATGGATGATGA", ARL1 = "TTGACGGTACCAGATGTTGAAGGCAAATCC", CD14 = "CCAGTCACGTTAGGCGATCTTGAACCGTAT")
samples <- c(ACGT = "A", TGCA = "B")
known <- c("AACCGG", "CCTTAA", "GGAATT", "TTGGCC")
molecules <- data.frame(
  index = rep(c("ACGT", "TGCA"), c(7, 5)),
  barcode = rep(c("AACCGG", "CCTTAA", "GGAATT", "AACCGG"), c(4, 3, 4, 1)),
  umi = c("CCCT", "GATC", "AAGT", "TTCA", "CAGA", "GGTA", "TACG", "ATAT", "CGCG", "ACAC", "GTGT", "CCCT"),
  gene = c("ACTB", "ACTB", "ARL1", "ARL1", "ACTB", "CD14", "CD14", "ACTB", "ARL1", "CD14", "CD14", "ACTB"),
  copies = c(5, 1, 1, 1, 3, 4, 2, 2, 1, 1, 1, 2))
reads <- with(molecules[rep(1:12, molecules$copies), ], data.frame(index, read1 = paste0(barcode, umi), read2 = unname(genes[gene])))
reads$read1[4] <- "AACCGTCCCT"
reads <- rbind(reads, data.frame(index = c("ACGT", "TGCA"), read1 = c("CACACAGGGG", "GGAATTTTTT"), read2 = c(genes[["ACTB"]], "AAAAAAAAAACCCCCCCCCCGGGGGGGGGG")))
cat(nrow(reads), "reads\n")

# Repair the barcodes.
repair <- function(barcode) {
  far <- sapply(strsplit(known, ""), function(k) sum(k != strsplit(barcode, "")[[1]]))
  if (sum(far <= 1) == 1) known[far <= 1] else NA
}
with_cell <- reads |> mutate(sample = samples[index], barcode = sapply(substr(read1, 1, 6), repair), umi = substr(read1, 7, 10)) |> filter(!is.na(barcode))

# Find the gene.
mapped <- with_cell |> mutate(cell = paste(sample, barcode, sep = "_"), gene = names(genes)[match(read2, genes)]) |> filter(!is.na(gene))

# Count molecules, not reads.
unique_molecules <- distinct(mapped, cell, gene, umi)
steps <- data.frame(step = c("all", "known barcode", "in a gene", "different molecules"), reads = c(nrow(reads), nrow(with_cell), nrow(mapped), nrow(unique_molecules)))
steps
save(steps, "steps.csv")

# Build the count matrix.
count_matrix <- table(unique_molecules$gene, unique_molecules$cell)
count_matrix
save(data.frame(gene = rownames(count_matrix), unclass(count_matrix)), "matrix.csv")
all_reads <- table(mapped$gene, mapped$cell)
pairs <- expand.grid(gene = rownames(count_matrix), cell = colnames(count_matrix), stringsAsFactors = FALSE)
pairs <- pairs |> mutate(row = paste(cell, gene), reads = as.vector(all_reads), molecules = as.vector(count_matrix))
save(pairs[, c("row", "reads", "molecules")], "pairs.csv")
bars <- rbind(data.frame(pairs[, 1:2], counted = "molecules", n = pairs$molecules), data.frame(pairs[, 1:2], counted = "reads", n = pairs$reads))
svg("counts.svg", 8, 3)
print(ggplot(bars, aes(gene, n, fill = counted)) + geom_col(position = "dodge") + facet_wrap(~cell, ncol = 4) + labs(x = "Gene", y = "Count") + theme_bw())
invisible(dev.off())
