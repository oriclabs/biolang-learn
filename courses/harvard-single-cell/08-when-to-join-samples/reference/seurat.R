# See why two samples of the same cells lie apart, and find best buddies by hand. The figures are the course's own code; the small example is ours.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7) { png(file, width * 100, 500, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

samples <- c("ctrl", "stim")
load_sample <- function(s) CreateSeuratObject(Read10X(paste0("data/", s, "_raw_feature_bc_matrix")), project = s, min.features = 100)
merged <- JoinLayers(merge(load_sample("ctrl"), load_sample("stim"), add.cell.ids = samples))
merged$sample <- merged$orig.ident
merged$log10GenesPerUMI <- log10(merged$nFeature_RNA) / log10(merged$nCount_RNA)
merged$mitoRatio <- PercentageFeatureSet(merged, pattern = "^MT-") / 100
good <- subset(merged, subset = nCount_RNA >= 500 & nFeature_RNA >= 250 & log10GenesPerUMI > 0.80 & mitoRatio < 0.20)
counts <- GetAssayData(good, layer = "counts")
filtered_seurat <- CreateSeuratObject(counts[Matrix::rowSums(counts > 0) >= 10, ], meta.data = good@meta.data)
filtered_seurat

# Draw the samples.
seurat_phase <- FindVariableFeatures(NormalizeData(filtered_seurat, verbose = FALSE), selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seurat_phase <- RunPCA(ScaleData(seurat_phase, verbose = FALSE), verbose = FALSE)
draw("pca_sample.png", DimPlot(seurat_phase, reduction = "pca", group.by = "sample"))

# Follow one gene.
draw("pca_lyz.png", FeaturePlot(seurat_phase, reduction = "pca", features = "LYZ"))
lyz <- data.frame(Embeddings(seurat_phase, "pca")[, 1:2], sample = seurat_phase$sample, lyz = FetchData(seurat_phase, "LYZ")[, 1])
centres <- lyz |> filter(lyz > 0) |> group_by(sample) |> summarise(cells = n(), pc_1 = mean(PC_1), pc_2 = mean(PC_2)) |> as.data.frame()
print(centres)
save(centres, "lyz.csv")

# Find best buddies.
cells <- data.frame(cell = c(paste0("c", 1:7), paste0("s", 1:6)), sample = rep(c("ctrl", "stim"), c(7, 6)),
                    type = c(rep(c("T cell", "monocyte"), each = 3), "platelet", rep(c("T cell", "monocyte"), each = 3)),
                    x = c(1.0, 1.5, 1.2, 6.0, 6.5, 6.2, 4.0, 2.1, 2.4, 2.3, 7.0, 7.6, 7.1), y = c(1.0, 1.4, 1.9, 2.0, 2.6, 1.5, -3.0, 5.1, 5.3, 6.0, 6.1, 6.5, 5.4))
ctrl <- cells[cells$sample == "ctrl", ]
stim <- cells[cells$sample == "stim", ]
apart <- sqrt(outer(ctrl$x, stim$x, "-")^2 + outer(ctrl$y, stim$y, "-")^2)
to_stim <- apply(apart, 1, which.min)
to_ctrl <- apply(apart, 2, which.min)
both <- which(to_ctrl[to_stim] == seq_along(to_stim))
to <- to_stim[both]
buddies <- data.frame(ctrl = ctrl$cell[both], stim = stim$cell[to], distance = apart[cbind(both, to)], shift_x = ctrl$x[both] - stim$x[to], shift_y = ctrl$y[both] - stim$y[to])
print(buddies)
save(buddies, "buddies.csv")

# Move the treated cells.
between <- as.matrix(dist(stim[, c("x", "y")]))
guide <- to[apply(between[, to, drop = FALSE], 1, which.min)]
by <- match(stim$cell[guide], buddies$stim)
moved <- data.frame(cell = stim$cell, x = stim$x + buddies$shift_x[by], y = stim$y + buddies$shift_y[by])
print(moved)
save(moved, "moved.csv")
