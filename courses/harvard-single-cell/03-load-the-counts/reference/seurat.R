# Load the counts of two samples of blood cells into one Seurat object. After the course's own code.
suppressPackageStartupMessages(library(Seurat))
save <- function(table, file) write.csv(table, file, row.names = FALSE)

# Look at the three files.
folder <- function(sample) paste0("data/", sample, "_raw_feature_bc_matrix")
barcodes <- readLines(file.path(folder("ctrl"), "barcodes.tsv.gz"))
features <- read.delim(file.path(folder("ctrl"), "features.tsv.gz"), header = FALSE)
cat(length(barcodes), "barcodes, the first is", barcodes[1], "\n")
head(features)

# Read one sample.
ctrl_counts <- Read10X(data.dir = folder("ctrl"))
dim(ctrl_counts)
ctrl <- CreateSeuratObject(counts = ctrl_counts, min.features = 100)
ctrl

# Read both samples in a loop.
sample_names <- c("ctrl", "stim")
list_seurat <- list()
for (sample in sample_names) {
  seurat_data <- Read10X(data.dir = folder(sample))
  list_seurat[[sample]] <- CreateSeuratObject(counts = seurat_data, min.features = 100, project = sample)
}
sizes <- data.frame(sample = sample_names, genes = sapply(list_seurat, nrow), cells = sapply(list_seurat, ncol))
sizes
save(sizes, "sizes.csv")

# Put them together.
merged_seurat <- merge(x = list_seurat[["ctrl"]], y = list_seurat[["stim"]], add.cell.id = c("ctrl", "stim"))
merged_seurat <- JoinLayers(merged_seurat)
merged_seurat
cells <- rbind(head(merged_seurat@meta.data), tail(merged_seurat@meta.data))
cells
save(data.frame(cell = rownames(cells), sample = cells$orig.ident, cells[, c("nCount_RNA", "nFeature_RNA")]), "cells.csv")
