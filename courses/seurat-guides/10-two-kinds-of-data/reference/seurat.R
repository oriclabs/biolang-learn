# Genes and proteins weighed for each cell: Seurat's guide to weighted nearest neighbours, its part on CITE-seq. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
options(future.globals.maxSize = 8e9)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1000, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Load the genes and the proteins.
untar("data/bmcite.SeuratData_0.3.0.tar.gz", files = "bmcite.SeuratData/data/bmcite.rda", exdir = "data")
load("data/bmcite.SeuratData/data/bmcite.rda")
bm <- suppressWarnings(UpdateSeuratObject(bmcite))
bm[["ADT"]] <- CreateAssay5Object(bm[["ADT"]]$counts)
bm[["RNA"]] <- CreateAssay5Object(bm[["RNA"]]$counts)
print(bm)

# Find the main directions of each.
DefaultAssay(bm) <- "RNA"
bm <- RunPCA(ScaleData(FindVariableFeatures(NormalizeData(bm, verbose = FALSE), verbose = FALSE), verbose = FALSE), verbose = FALSE)
DefaultAssay(bm) <- "ADT"
VariableFeatures(bm) <- rownames(bm[["ADT"]])
bm <- NormalizeData(bm, normalization.method = "CLR", margin = 2, verbose = FALSE)
bm <- suppressWarnings(RunPCA(ScaleData(bm, verbose = FALSE), reduction.name = "apca", verbose = FALSE))
save(data.frame(component = 1:18, genes = Stdev(bm, "pca")[1:18], proteins = Stdev(bm, "apca")[1:18]), "components.csv")

# Weigh the two for each cell.
bm <- FindMultiModalNeighbors(bm, reduction.list = list("pca", "apca"), dims.list = list(1:30, 1:18), modality.weight.name = "RNA.weight", verbose = FALSE)
save(data.frame(cell = colnames(bm), weight = bm$RNA.weight), "weights.csv")

# Group the cells and draw their map.
bm <- RunUMAP(bm, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_", verbose = FALSE)
bm <- FindClusters(bm, graph.name = "wsnn", algorithm = 3, resolution = 2, verbose = FALSE)
groups <- as.data.frame(table(group = bm$seurat_clusters), responseName = "cells")
cat(nrow(groups), "groups\n")
save(groups, "groups.csv")
types <- as.data.frame(table(bm$seurat_clusters, bm$celltype.l2))
types <- types[types$Freq > 0, ]
save(data.frame(group_and_type = paste(types$Var1, types$Var2), cells = types$Freq), "types.csv")
p1 <- DimPlot(bm, reduction = "wnn.umap", label = TRUE, repel = TRUE, label.size = 2.5) + NoLegend()
p2 <- DimPlot(bm, reduction = "wnn.umap", group.by = "celltype.l2", label = TRUE, repel = TRUE, label.size = 2.5) + NoLegend()
draw("map.png", p1 + p2)

# Compare with the maps of one kind alone.
bm <- RunUMAP(bm, reduction = "pca", dims = 1:30, assay = "RNA", reduction.name = "rna.umap", reduction.key = "rnaUMAP_", verbose = FALSE)
bm <- RunUMAP(bm, reduction = "apca", dims = 1:18, assay = "ADT", reduction.name = "adt.umap", reduction.key = "adtUMAP_", verbose = FALSE)
p3 <- DimPlot(bm, reduction = "rna.umap", group.by = "celltype.l2", label = TRUE, repel = TRUE, label.size = 2.5) + NoLegend()
p4 <- DimPlot(bm, reduction = "adt.umap", group.by = "celltype.l2", label = TRUE, repel = TRUE, label.size = 2.5) + NoLegend()
draw("alone.png", p3 + p4)

# Look at known markers.
p5 <- FeaturePlot(bm, features = c("adt_CD45RA", "adt_CD16", "adt_CD161"), reduction = "wnn.umap", max.cutoff = 2, cols = c("lightgrey", "darkgreen"), ncol = 3)
p6 <- FeaturePlot(bm, features = c("rna_TRDC", "rna_MPO", "rna_AVP"), reduction = "wnn.umap", max.cutoff = 3, ncol = 3)
draw("markers.png", p5 / p6, 1000, 700)

# See which kind counts where.
weights <- aggregate(list(weight = bm$RNA.weight), list(type = bm$celltype.l2), mean)
print(weights[order(-weights$weight), ])
save(weights, "type_weights.csv")
draw("weights.png", VlnPlot(bm, features = "RNA.weight", group.by = "celltype.l2", sort = TRUE, pt.size = 0.1) + NoLegend())
if (nzchar(Sys.getenv("KEEP"))) { e <- function(r, f) write.table(Embeddings(bm, r), f, sep = ",", row.names = FALSE, col.names = FALSE)
  e("wnn.umap", "k_wnn.csv"); e("rna.umap", "k_rna.csv"); e("adt.umap", "k_adt.csv"); e("pca", "k_pca.csv"); e("apca", "k_apca.csv")
  write.table(bm[["weighted.nn"]]@nn.idx, "k_nn.csv", sep = ",", row.names = FALSE, col.names = FALSE); write.table(bm[["weighted.nn"]]@nn.dist, "k_nd.csv", sep = ",", row.names = FALSE, col.names = FALSE)
  saveRDS(bm[["wsnn"]], "k_wsnn.rds"); write.csv(bm$seurat_clusters, "k_clusters.csv"); for (a in 1:4) if (a < 4) write.csv(FindClusters(bm, graph.name = "wsnn", algorithm = a, resolution = 2, verbose = FALSE)$seurat_clusters, paste0("k_algo", a, ".csv")) }
