# Genes in their places: the Visium part of Seurat's guide to spatial data. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 900, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
read <- function(name) {
  from <- paste0("data/V1_Mouse_Brain_Sagittal_", name)
  untar(paste0(from, "_spatial.tar.gz"), exdir = name)
  file.copy(paste0(from, "_filtered_feature_bc_matrix.h5"), file.path(name, "filtered_feature_bc_matrix.h5"))
  slice <- suppressWarnings(Load10X_Spatial(name, slice = tolower(name)))
  slice$orig.ident <- tolower(name)
  slice
}

# Load a slice of brain and look at it.
brain <- read("Anterior")
cat(nrow(brain), "genes in", ncol(brain), "spots\n")
Idents(brain) <- "orig.ident"
plot1 <- VlnPlot(brain, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
draw("depth.png", plot1, 450)
draw("depth-map.png", SpatialFeaturePlot(brain, features = "nCount_Spatial") + theme(legend.position = "right"), 700)
places <- GetTissueCoordinates(brain)
save(data.frame(spot = places$cell, x = places$x, y = places$y, counts = brain$nCount_Spatial), "spots.csv")

# Make the spots comparable.
brain <- SCTransform(brain, assay = "Spatial", verbose = FALSE)
save(data.frame(rank = 1:20, gene = VariableFeatures(brain)[1:20]), "variable_genes.csv")
draw("two-genes.png", SpatialFeaturePlot(brain, features = c("Hpca", "Ttr")), 1000)
draw("sizes.png", SpatialFeaturePlot(brain, features = "Ttr", pt.size.factor = 1) + SpatialFeaturePlot(brain, features = "Ttr", alpha = c(0.1, 1)), 1000)

# Group the spots.
brain <- RunPCA(brain, assay = "SCT", verbose = FALSE)
brain <- FindNeighbors(brain, reduction = "pca", dims = 1:30, verbose = FALSE)
brain <- FindClusters(brain, verbose = FALSE)
brain <- RunUMAP(brain, reduction = "pca", dims = 1:30, verbose = FALSE)
sizes <- as.data.frame(table(group = Idents(brain)), responseName = "spots")
save(sizes, "groups.csv")
draw("map.png", DimPlot(brain, reduction = "umap", label = TRUE))
draw("tissue.png", SpatialDimPlot(brain, label = TRUE, label.size = 3), 800, 600)
draw("each-group.png", SpatialDimPlot(brain, cells.highlight = CellsByIdentities(object = brain, idents = c(2, 1, 4, 3, 5, 8)), facet.highlight = TRUE, ncol = 3) & theme(plot.margin = unit(c(1, 1, 1, 1), "mm")), 1000, 700)

# Find genes that depend on place.
de_markers <- FindMarkers(brain, ident.1 = 5, ident.2 = 7, verbose = FALSE)
save(data.frame(gene = rownames(de_markers), avg_log2FC = de_markers$avg_log2FC, pct.1 = de_markers$pct.1, pct.2 = de_markers$pct.2, p_val_adj = de_markers$p_val_adj)[1:15, ], "markers.csv")
draw("markers.png", SpatialFeaturePlot(brain, features = rownames(de_markers)[1:3], alpha = c(0.1, 1), ncol = 3), 1000)
brain <- FindSpatiallyVariableFeatures(brain, features = VariableFeatures(brain)[1:1000], selection.method = "moransi", verbose = FALSE)
top <- head(SpatiallyVariableFeatures(brain, method = "moransi"), 12)
found <- brain[["SCT"]][[]][top, ]
save(data.frame(gene = top, morans_i = found$MoransI_observed), "spatial_genes.csv")
draw("spatial-genes.png", SpatialFeaturePlot(brain, features = top[1:6], ncol = 3, alpha = c(0.1, 1)) & theme(plot.margin = unit(c(1, 1, 1, 1), "mm")), 1000, 800)

# Cut out the cortex.
brain_sub <- subset(brain, idents = c(1, 2, 3, 4, 6, 7))
brain_sub[["anterior"]] <- Crop(brain_sub[["anterior"]], x = c(150, 500), y = c(0, 425))
m <- 0.6
b <- -550
coords <- GetTissueCoordinates(brain_sub, scale = "lowres")
cortex <- subset(brain_sub, cells = coords$cell[-coords$y >= m * coords$x + b])
save(as.data.frame(table(group = droplevels(Idents(cortex))), responseName = "spots"), "cortex.csv")
draw("cortex.png", SpatialDimPlot(cortex, crop = TRUE, label = TRUE) + SpatialDimPlot(cortex, crop = FALSE, label = TRUE, pt.size.factor = 1, label.size = 3), 1000)

# Join two slices.
brain2 <- read("Posterior")
brain2 <- SCTransform(brain2, assay = "Spatial", verbose = FALSE)
brain.merge <- merge(brain, brain2)
DefaultAssay(brain.merge) <- "SCT"
VariableFeatures(brain.merge) <- c(VariableFeatures(brain), VariableFeatures(brain2))
brain.merge <- RunPCA(brain.merge, verbose = FALSE)
brain.merge <- FindNeighbors(brain.merge, dims = 1:30, verbose = FALSE)
brain.merge <- FindClusters(brain.merge, verbose = FALSE)
brain.merge <- RunUMAP(brain.merge, dims = 1:30, verbose = FALSE)
both <- as.data.frame.matrix(table(Idents(brain.merge), brain.merge$orig.ident))
save(data.frame(group = rownames(both), both), "both.csv")
draw("both-map.png", DimPlot(brain.merge, reduction = "umap", group.by = c("ident", "orig.ident")), 1100)
draw("both-tissue.png", SpatialDimPlot(brain.merge), 1100, 600)
draw("both-genes.png", SpatialFeaturePlot(brain.merge, features = c("Hpca", "Plp1")), 900, 900)
if (nzchar(Sys.getenv("KEEP"))) { w <- function(m, f) write.table(format(m, digits = 17), f, sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE); w(Embeddings(brain, "pca"), "k_pca.csv"); w(Embeddings(brain, "umap"), "k_umap.csv"); w(Embeddings(brain.merge, "pca"), "k_pca2.csv"); w(Embeddings(brain.merge, "umap"), "k_umap2.csv"); writeLines(rownames(Loadings(brain.merge, "pca")), "k_genes2.txt"); writeLines(as.character(Idents(brain)), "k_groups.txt") }
