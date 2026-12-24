# Two samples normalized by models of their own and brought together: the second part of Seurat's introduction to
# integration. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
options(future.globals.maxSize = 8e9)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1000, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Normalize each sample with a model of its own.
untar("data/ifnb.SeuratData_3.1.0.tar.gz", files = "ifnb.SeuratData/data/ifnb.rda", exdir = "data")
load("data/ifnb.SeuratData/data/ifnb.rda")
ifnb <- suppressWarnings(UpdateSeuratObject(ifnb))
ifnb[["RNA"]] <- as(ifnb[["RNA"]], Class = "Assay5")
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$stim)
ifnb <- SCTransform(ifnb, verbose = FALSE)
save(data.frame(gene = head(VariableFeatures(ifnb), 10), rank = 1:10), "variable_genes.csv")
ifnb <- RunPCA(ifnb, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(ifnb, "pca")[1:20]), "components.csv")
ifnb <- RunUMAP(ifnb, dims = 1:30, verbose = FALSE)
draw("apart.png", DimPlot(ifnb, reduction = "umap", group.by = c("stim", "seurat_annotations")))

# Bring the samples together.
ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration, normalization.method = "SCT", verbose = FALSE)
ifnb <- FindNeighbors(ifnb, reduction = "integrated.dr", dims = 1:30, verbose = FALSE)
ifnb <- FindClusters(ifnb, resolution = 0.6, verbose = FALSE)
groups <- as.data.frame.matrix(table(Idents(ifnb), ifnb$stim))
groups <- data.frame(group = rownames(groups), CTRL = groups$CTRL, STIM = groups$STIM)
print(groups)
save(groups, "groups.csv")
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.dr", verbose = FALSE)
draw("together.png", DimPlot(ifnb, reduction = "umap", group.by = c("stim", "seurat_annotations")))

# Bring the counts to one depth and test.
ifnb <- PrepSCTFindMarkers(ifnb, verbose = FALSE)
ifnb$celltype.stim <- paste(ifnb$seurat_annotations, ifnb$stim, sep = "_")
Idents(ifnb) <- "celltype.stim"
found <- head(FindMarkers(ifnb, ident.1 = "B_STIM", ident.2 = "B_CTRL", verbose = FALSE), n = 15)
print(found)
save(data.frame(gene = rownames(found), avg_log2FC = found$avg_log2FC, pct.1 = found$pct.1, pct.2 = found$pct.2, p_val_adj = found$p_val_adj), "b_cells.csv")
