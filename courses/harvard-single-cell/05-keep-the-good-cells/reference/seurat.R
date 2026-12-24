# Measure the quality of every cell, look at it, and keep the good cells and genes. The course's own code, with the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)

samples <- c("ctrl", "stim")
load <- function(s) CreateSeuratObject(Read10X(paste0("data/", s, "_raw_feature_bc_matrix")), project = s, min.features = 100)
merged_seurat <- merge(load("ctrl"), load("stim"), add.cell.ids = samples)
merged_seurat <- JoinLayers(merged_seurat)

# Measure each cell.
merged_seurat$cells <- rownames(merged_seurat@meta.data)
merged_seurat$sample <- merged_seurat$orig.ident
merged_seurat$log10GenesPerUMI <- log10(merged_seurat$nFeature_RNA) / log10(merged_seurat$nCount_RNA)
merged_seurat$mitoRatio <- PercentageFeatureSet(object = merged_seurat, pattern = "^MT-")
merged_seurat$mitoRatio <- merged_seurat@meta.data$mitoRatio / 100
metadata <- merged_seurat@meta.data
head(metadata)
save(head(metadata, 6) |> select(cell = cells, sample, nCount_RNA, nFeature_RNA, log10GenesPerUMI, mitoRatio), "measures.csv")

# Draw the measures.
draw <- function(metadata, prefix, genes_limit) {
  file <- function(name) svg(paste0(prefix, "_", name, ".svg"), 7, 5)
  file("cells")
  print(metadata %>% ggplot(aes(x = sample, fill = sample)) + geom_bar() + theme_classic() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold")) + ggtitle("NCells"))
  dev.off(); file("umis")
  print(metadata %>% ggplot(aes(color = sample, x = nCount_RNA, fill = sample)) + geom_density(alpha = 0.2) +
    scale_x_log10() + theme_classic() + ylab("Cell density") + geom_vline(xintercept = 500))
  dev.off(); file("genes")
  print(metadata %>% ggplot(aes(color = sample, x = nFeature_RNA, fill = sample)) + geom_density(alpha = 0.2) +
    theme_classic() + scale_x_log10() + geom_vline(xintercept = genes_limit))
  dev.off(); file("complexity")
  print(metadata %>% ggplot(aes(x = log10GenesPerUMI, color = sample, fill = sample)) + geom_density(alpha = 0.2) +
    theme_classic() + geom_vline(xintercept = 0.8))
  dev.off(); file("mito")
  print(metadata %>% ggplot(aes(color = sample, x = mitoRatio, fill = sample)) + geom_density(alpha = 0.2) +
    scale_x_log10() + theme_classic() + geom_vline(xintercept = 0.2))
  dev.off(); png(paste0(prefix, "_joint.png"), 700, 500, res = 100, type = "cairo")
  print(metadata %>% ggplot(aes(x = nCount_RNA, y = nFeature_RNA, color = mitoRatio)) + geom_point() +
    scale_colour_gradient(low = "gray90", high = "black") + stat_smooth(method = lm) + scale_x_log10() + scale_y_log10() +
    theme_classic() + geom_vline(xintercept = 500) + geom_hline(yintercept = 250) + facet_wrap(~sample))
  invisible(dev.off())
}
draw(metadata, "all", 300)

# Keep the good cells.
filtered_seurat <- subset(x = merged_seurat, subset = (nCount_RNA >= 500) & (nFeature_RNA >= 250) & (log10GenesPerUMI > 0.80) & (mitoRatio < 0.20))
cat(ncol(filtered_seurat), "of", ncol(merged_seurat), "cells are kept\n")

# Keep the genes seen in ten cells or more.
counts <- GetAssayData(object = filtered_seurat, layer = "counts")
nonzero <- counts > 0
keep_genes <- Matrix::rowSums(nonzero) >= 10
filtered_counts <- counts[keep_genes, ]
filtered_seurat <- CreateSeuratObject(filtered_counts, meta.data = filtered_seurat@meta.data)
cat(nrow(filtered_seurat), "of", nrow(merged_seurat), "genes are kept\n")

# Look again.
metadata_clean <- metadata[colnames(filtered_seurat), ]
draw(metadata_clean, "clean", 250)
summary <- metadata |> mutate(good = cells %in% metadata_clean$cells) |> group_by(sample) |>
  summarise(before = n(), after = sum(good), umis_before = median(nCount_RNA), umis_after = median(nCount_RNA[good]), genes_before = median(nFeature_RNA), genes_after = median(nFeature_RNA[good]))
summary
save(summary, "summary.csv")
save(data.frame(what = c("cells", "genes"), before = c(ncol(merged_seurat), nrow(merged_seurat)), after = c(ncol(filtered_seurat), nrow(filtered_seurat))), "size.csv")
