# Group the joined cells by their neighbours with the Leiden method, and draw them on a map. The course's own code, with the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
set.seed(1234)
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

options(future.globals.maxSize = 8000 * 1024^2)
split_seurat <- SplitObject(filtered_seurat, split.by = "sample")
for (i in seq_along(split_seurat)) {
  split_seurat[[i]] <- SCTransform(split_seurat[[i]], vars.to.regress = "mitoRatio", vst.flavor = "v2", verbose = FALSE)
}
integ_features <- SelectIntegrationFeatures(object.list = split_seurat, nfeatures = 3000)
split_seurat <- PrepSCTIntegration(object.list = split_seurat, anchor.features = integ_features)
integ_anchors <- FindIntegrationAnchors(object.list = split_seurat, normalization.method = "SCT", anchor.features = integ_features, verbose = FALSE)

# Join the samples.
seurat_integrated <- IntegrateData(anchorset = integ_anchors, normalization.method = "SCT", verbose = FALSE)
seurat_integrated[["RNA"]] <- JoinLayers(seurat_integrated[["RNA"]])
seurat_integrated <- RunPCA(object = seurat_integrated, verbose = FALSE)
seurat_integrated

# Look at the components.
print(x = seurat_integrated[["pca"]], dims = 1:10, nfeatures = 5)
ends <- lapply(1:10, function(k) TopFeatures(seurat_integrated[["pca"]], dim = k, nfeatures = 10, balanced = TRUE))
top <- data.frame(component = paste0("PC_", 1:10), positive = sapply(ends, function(e) paste(e$positive, collapse = " ")), negative = sapply(ends, function(e) paste(e$negative, collapse = " ")))
save(top, "genes.csv")
png("heatmap.png", 700, 500, res = 100, type = "cairo")
DimHeatmap(seurat_integrated, dims = 1:9, cells = 500, balanced = TRUE)
invisible(dev.off())

# Choose how many components.
draw("elbow.png", ElbowPlot(object = seurat_integrated, ndims = 40))
spread <- data.frame(component = 1:40, sd = Stdev(seurat_integrated, "pca")[1:40])
print(head(spread, 10))
save(spread, "spread.csv")

# Connect each cell to its neighbours.
seurat_integrated <- FindNeighbors(seurat_integrated, dims = 1:40, verbose = FALSE)
seurat_integrated@graphs

# Draw a map of the cells.
seurat_integrated <- RunUMAP(seurat_integrated, reduction = "pca", dims = 1:40, seed.use = 1234, verbose = FALSE)
draw("map_sample.png", DimPlot(seurat_integrated, reduction = "umap", group.by = "sample"))

# Group the cells.
fine <- c(0.4, 0.6, 0.8, 1.0, 1.4)
seurat_integrated <- FindClusters(seurat_integrated, algorithm = 4, resolution = fine, random.seed = 1234, verbose = FALSE)
found <- data.frame(resolution = fine, groups = sapply(fine, function(r) length(unique(seurat_integrated[[paste0("integrated_snn_res.", r)]][, 1]))))
print(found)
save(found, "groups.csv")
sizes <- as.data.frame(table(group = seurat_integrated$integrated_snn_res.0.8), responseName = "cells")
print(sizes)
save(sizes, "sizes.csv")
draw("map_0.8.png", DimPlot(seurat_integrated, group.by = "integrated_snn_res.0.8", reduction = "umap", label = TRUE, label.size = 6))
draw("map_0.4.png", DimPlot(seurat_integrated, group.by = "integrated_snn_res.0.4", reduction = "umap", label = TRUE, label.size = 6))
