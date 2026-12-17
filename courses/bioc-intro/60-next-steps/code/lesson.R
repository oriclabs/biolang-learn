# Next steps: the counts of the RNA-seq table kept together with what is known about the
# samples and the genes, as Bioconductor's SummarizedExperiment keeps them, subset as one,
# then worked on as one long table, as tidySummarizedExperiment does.
# Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
# influenza infection (Blackmore and others, 2017).
library(biolang)
words <- function(x) paste(x, collapse = " ")

# Read the three tables.
# BioLang reads the CSV files; base R holds them.
counts <- bl$read_csv("data/count_matrix.csv")
names(counts)[1] <- "gene"
samples <- setdiff(names(counts), "gene")
count_matrix <- as.matrix(counts[samples])
cat(sprintf("count_matrix %d genes x %d samples\n", nrow(count_matrix), ncol(count_matrix)))
first_rows <- sapply(1:5, function(i) sprintf("%s %s", counts$gene[i], words(count_matrix[i, 1:3])))
cat(sprintf("first five genes, first three samples: %s\n", paste(first_rows, collapse = "; ")))
sample_metadata <- bl$read_csv("data/sample_metadata.csv")
cat(sprintf("sample_metadata %d rows, %d columns: %s\n", nrow(sample_metadata), ncol(sample_metadata), words(names(sample_metadata))))
gene_metadata <- bl$read_csv("data/gene_metadata.csv")
cat(sprintf("gene_metadata %d rows, %d columns\n", nrow(gene_metadata), ncol(gene_metadata)))

# Put them together.
cat(sprintf("genes in the same order %s; samples in the same order %s\n",
  tolower(identical(counts$gene, gene_metadata$gene)), tolower(identical(samples, sample_metadata$sample))))
se <- list(assay = counts, col_data = sample_metadata, row_data = gene_metadata)
describe <- function(e) sprintf("%d genes x %d samples", nrow(e$assay), nrow(e$col_data))
cat(sprintf("se %s; assay columns %d, colData %d columns, rowData %d columns\n", describe(se), ncol(se$assay) - 1, ncol(se$col_data), ncol(se$row_data)))

# Take a subset.
subset_se <- function(e, rows, cols) {
  names <- e$col_data$sample[cols]
  list(assay = e$assay[rows, c("gene", names)], col_data = e$col_data[cols, ], row_data = e$row_data[rows, ])
}
se1 <- subset_se(se, 1:5, 1:3)
cat(sprintf("se[1:5, 1:3] %s: genes %s; samples %s\n", describe(se1), words(se1$row_data$gene), words(se1$col_data$sample)))
mirna <- subset_se(se, which(se$row_data$gene_biotype == "miRNA"), which(se$col_data$infection == "NonInfected"))
cat(sprintf("miRNA genes in samples not infected: %s; genes %s\n", describe(mirna), words(mirna$row_data$gene)))
write.csv(mirna$assay, "mirna_noninfected.csv", row.names = FALSE)
not_day4 <- subset_se(se, 1:3, which(se$col_data$time != 4))
cat(sprintf("first three genes, not day 4: %s\n", describe(not_day4)))
write.csv(not_day4$assay, "first_genes_not_day4.csv", row.names = FALSE)

# The same from the long table.
rna <- bl$read_csv("data/rnaseq.csv")
long_way <- rna[rna$gene %in% c("Asl", "Apod", "Cyd2d22") & rna$time != 4, "expression", drop = FALSE]
cat(sprintf("from rnaseq.csv: %d values (Cyd2d22 is a typo in the course, so only Asl and Apod)\n", nrow(long_way)))

# Add sample information.
se$col_data$center <- rep("University of Illinois", nrow(se$col_data))
cat(sprintf("colData now %d columns, the last %s: %s\n", ncol(se$col_data), names(se$col_data)[10], se$col_data$center[1]))

# Work on it as one long table.
long <- data.frame(gene = rep(se$assay$gene, each = length(samples)), sample = rep(samples, nrow(se$assay)),
  counts = as.vector(t(as.matrix(se$assay[samples]))))
long <- cbind(long, se$col_data[match(long$sample, se$col_data$sample), setdiff(names(se$col_data), "sample")])
cat(sprintf("as a long table %d rows, %d columns\n", nrow(long), ncol(long)))
cat(sprintf("sample GSM2545336: %d rows; females: %d rows\n", sum(long$sample == "GSM2545336"), sum(long$sex == "Female")))
cat(sprintf("sample and sex only: %d columns\n", ncol(long[, c("sample", "sex")])))
moved <- transform(long, center = "Heidelberg University")
cat(sprintf("center changed to %s\n", moved$center[1]))
total_counts <- aggregate(counts ~ sample, data = long, FUN = sum)
names(total_counts)[2] <- "total_counts"
most <- total_counts[order(-total_counts$total_counts), ][1, ]
least <- total_counts[order(total_counts$total_counts), ][1, ]
cat(sprintf("total counts: most %s %d, least %s %d\n", most$sample, most$total_counts, least$sample, least$total_counts))
write.csv(total_counts, "total_counts.csv", row.names = FALSE)

# Draw the counts of each sample.
long$counts1 <- long$counts + 1
invisible(bl$save_svg(bl$layered_plot(long, list(x = "counts1", group = "sample", color_by = "infection", x_scale = "log10", theme = "bw",
  xlabel = "counts + 1", width = 504L, height = 504L, layers = list(list(geom = "density")))), "counts_density.svg"))
cat("saved mirna_noninfected.csv first_genes_not_day4.csv total_counts.csv counts_density.svg\n")
