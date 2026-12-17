# The course's own code, episode "Next steps" (60-next-steps.Rmd), chunk by chunk.
# Changes: the three tables are read from data/ (the course's hidden chunk that makes them from
# rnaseq.csv is left out: they are in the course's repository); print() shows what the course's
# console shows; the subset tables and the figure are saved. saveRDS/readRDS (not run in the
# course) are left out. The tidyverse packages used are loaded by name.
for (p in c("dplyr", "ggplot2", "readr")) suppressPackageStartupMessages(library(p, character.only = TRUE))
options(dplyr.summarise.inform = FALSE)
# Read the three tables.
count_matrix <- read.csv("data/count_matrix.csv",
                         row.names = 1) |>
    as.matrix()
print(count_matrix[1:5, ])
print(dim(count_matrix))
sample_metadata <- read.csv("data/sample_metadata.csv")
print(sample_metadata)
print(dim(sample_metadata))
gene_metadata <- read.csv("data/gene_metadata.csv")
print(gene_metadata[1:10, 1:4])
print(dim(gene_metadata))
# Put them together.
suppressPackageStartupMessages(library("SummarizedExperiment"))
stopifnot(rownames(count_matrix) == gene_metadata$gene)
stopifnot(colnames(count_matrix) == sample_metadata$sample)
se <- SummarizedExperiment(assays = list(counts = count_matrix),
                           colData = sample_metadata,
                           rowData = gene_metadata)
print(se)
print(head(assay(se)))
print(dim(assay(se)))
print(colData(se))
print(dim(colData(se)))
print(head(rowData(se)))
print(dim(rowData(se)))
# Take a subset.
se1 <- se[1:5, 1:3]
print(se1)
print(colData(se1))
print(rowData(se1))
se1 <- se[rowData(se)$gene_biotype == "miRNA",
          colData(se)$infection == "NonInfected"]
print(se1)
print(assay(se1))
print(colData(se1))
print(rowData(se1))
write.csv(data.frame(gene = rownames(se1), assay(se1), check.names = FALSE), "mirna_noninfected.csv", row.names = FALSE)
first <- assay(se)[1:3, colData(se)$time != 4]
print(first)
print(assay(se)[1:3, colData(se)$time == 0 | colData(se)$time == 8])
write.csv(data.frame(gene = rownames(first), first, check.names = FALSE), "first_genes_not_day4.csv", row.names = FALSE)
# The same from the long table.
rna <- read_csv("data/rnaseq.csv", show_col_types = FALSE)
print(rna |>
    filter(gene %in% c("Asl", "Apod", "Cyd2d22")) |>
    filter(time != 4) |>
    select(expression))
# Add sample information.
colData(se)$center <- rep("University of Illinois", nrow(colData(se)))
print(colData(se))
print(se)
# Work on it as one long table.
suppressPackageStartupMessages(library("tidySummarizedExperiment"))
print(se)
print(se |> filter(sample == "GSM2545336"))
print(se |> filter(sex == "Female"))
print(se |> select(sample, sex))
print(se |> mutate(center = "Heidelberg University"))
total_counts <- se |>
    group_by(.sample) |>
    summarise(total_counts=sum(counts))
print(total_counts)
total_counts <- as.data.frame(total_counts)
names(total_counts)[1] <- "sample"
write.csv(total_counts, "total_counts.csv", row.names = FALSE)
# Draw the counts of each sample.
svg("counts_density.svg", width = 7, height = 7)
print(se |>
    ggplot(aes(counts + 1, group=.sample, color=infection)) +
    geom_density() +
    scale_x_log10() +
    theme_bw())
invisible(dev.off())
