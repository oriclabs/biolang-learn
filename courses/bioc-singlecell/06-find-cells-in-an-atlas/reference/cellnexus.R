# The course's episode "Accessing data from the Human Cell Atlas", with tables of its results.
# cellNexus 0.99.30, the version of the course. The files it would download lie in data/ and are put where it looks for them.
suppressPackageStartupMessages({ library(cellNexus); library(dplyr); library(SingleCellExperiment) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
cache <- file.path(getwd(), "cellnexus-cache")
dir.create(file.path(cache, "hca_2024/0.4.1/counts"), recursive = TRUE, showWarnings = FALSE)
invisible(file.copy("data/metadata.parquet", file.path(cache, basename(cellNexus::SAMPLE_DATABASE_URL))))
invisible(file.copy(list.files("data", "h5ad$", full.names = TRUE), file.path(cache, "hca_2024/0.4.1/counts")))

# Look at the table of cells.
metadata <- get_metadata(cloud_metadata = cellNexus::SAMPLE_DATABASE_URL, cache_directory = cache) |> collect()
metadata |> select(1:10) |> glimpse()

# Count what is there.
tissues <- metadata |> distinct(tissue_groups, dataset_id) |> dplyr::count(tissue_groups) |> arrange(-n)
head(tissues)
save(tissues |> select(tissue = tissue_groups, studies = n), "studies.csv")
origins <- metadata |> distinct(imputed_ethnicity, dataset_id) |> dplyr::count(imputed_ethnicity)
origins
save(origins |> filter(!is.na(imputed_ethnicity)) |> select(origin = imputed_ethnicity, studies = n), "origins.csv")
save(metadata |> dplyr::count(tissue_groups) |> arrange(-n) |> select(tissue = tissue_groups, cells = n), "tissues.csv")

# Choose cells.
sample_subset <- metadata |> filter(cell_type_unified_ensemble == "cd4 tcm" & tissue_groups == "respiratory system")
nrow(sample_subset)

# Fetch their counts.
sce <- sample_subset |> get_single_cell_experiment(cache_directory = cache)
sce
key <- function(x) paste(x$file_id_cellNexus_single_cell, sub("_[0-9]+$", "", colnames(x)))

# Look at one gene.
# The course downloads the counts per million; they are the counts over their sum, times a million.
total <- Matrix::colSums(counts(sce))
fcn1 <- as.vector(counts(sce)["ENSG00000085265", ]) / total * 1e6
save(data.frame(cell = key(sce), total = total, fcn1 = fcn1), "cells.csv")
cat("FCN1 is on in", sum(fcn1 > 0), "of", length(fcn1), "cells,", mean(fcn1), "per million on average\n")

# Check what you got.
file <- substr(sce$file_id_cellNexus_single_cell, 1, 8)
files <- data.frame(file = sort(unique(file))) |> rowwise() |> mutate(cells = sum(.env$file == file), median_total = median(total[.env$file == file]), whole = sum(abs(total[.env$file == file] - round(total[.env$file == file])) < 1e-6)) |> ungroup()
save(print(as.data.frame(files)), "files.csv")

# Ask for a rare group.
good <- metadata |> keep_quality_cells()
rare <- good |> filter(tissue_groups == "respiratory system" & cell_type_unified_ensemble == "t cd4" & imputed_ethnicity == "East Asian")
c(nrow(good), nrow(rare))
group <- rare |> get_single_cell_experiment(cache_directory = cache)
group
save(data.frame(cell = key(group), total = Matrix::colSums(counts(group))), "rare.csv")
