# Bringing the cells of two conditions together: Seurat's introduction to integration. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(cowplot); library(patchwork) })
options(future.globals.maxSize = 8e9)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1000, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
sizes <- function(object) { t <- as.data.frame.matrix(table(Idents(object), object$stim)); data.frame(group = rownames(t), CTRL = t$CTRL, STIM = t$STIM) }

# Load the cells of two conditions.
untar("data/ifnb.SeuratData_3.1.0.tar.gz", files = "ifnb.SeuratData/data/ifnb.rda", exdir = "data")
load("data/ifnb.SeuratData/data/ifnb.rda")
ifnb <- suppressWarnings(UpdateSeuratObject(ifnb))
ifnb[["RNA"]] <- as(ifnb[["RNA"]], Class = "Assay5")
ifnb[["RNA"]] <- split(ifnb[["RNA"]], f = ifnb$stim)
print(ifnb)

# Group the cells without bringing the conditions together.
ifnb <- NormalizeData(ifnb, verbose = FALSE)
ifnb <- FindVariableFeatures(ifnb, verbose = FALSE)
save(data.frame(gene = head(VariableFeatures(ifnb), 10), rank = 1:10), "variable_genes.csv")
ifnb <- ScaleData(ifnb, verbose = FALSE)
ifnb <- RunPCA(ifnb, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(ifnb, "pca")[1:20]), "components.csv")
ifnb <- FindNeighbors(ifnb, dims = 1:30, reduction = "pca", verbose = FALSE)
ifnb <- FindClusters(ifnb, resolution = 2, verbose = FALSE)
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated", verbose = FALSE)
save(sizes(ifnb), "groups_apart.csv")
draw("apart.png", DimPlot(ifnb, reduction = "umap.unintegrated", group.by = c("stim", "seurat_clusters")))

# Bring the conditions together.
ifnb <- IntegrateLayers(object = ifnb, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca", verbose = FALSE)
ifnb[["RNA"]] <- JoinLayers(ifnb[["RNA"]])
ifnb <- FindNeighbors(ifnb, reduction = "integrated.cca", dims = 1:30, verbose = FALSE)
ifnb <- FindClusters(ifnb, resolution = 1, verbose = FALSE)
ifnb <- RunUMAP(ifnb, dims = 1:30, reduction = "integrated.cca", verbose = FALSE)
print(sizes(ifnb))
save(sizes(ifnb), "groups_together.csv")
draw("together.png", DimPlot(ifnb, reduction = "umap", group.by = c("stim", "seurat_annotations")))
draw("side-by-side.png", DimPlot(ifnb, reduction = "umap", split.by = "stim"))

# Find markers that hold in both conditions.
Idents(ifnb) <- "seurat_annotations"
nk <- head(FindConservedMarkers(ifnb, ident.1 = "NK", grouping.var = "stim", verbose = FALSE), 6)
print(nk)
save(data.frame(gene = rownames(nk), CTRL_change = nk$CTRL_avg_log2FC, STIM_change = nk$STIM_avg_log2FC, CTRL_share = nk$CTRL_pct.1, STIM_share = nk$STIM_pct.1, max_pval = nk$max_pval), "conserved.csv")
Idents(ifnb) <- factor(Idents(ifnb), levels = c("pDC", "Eryth", "Mk", "DC", "CD14 Mono", "CD16 Mono", "B Activated", "B", "CD8 T", "NK", "T activated", "CD4 Naive T", "CD4 Memory T"))
markers <- c("CD3D", "CREM", "HSPH1", "SELL", "GIMAP5", "CACYBP", "GNLY", "NKG7", "CCL5", "CD8A", "MS4A1", "CD79A", "MIR155HG", "NME1", "FCGR3A", "VMO1", "CCL2", "S100A9", "HLA-DQA1", "GPR183", "PPBP", "GNG11", "HBA2", "HBB", "TSPAN13", "IL3RA", "IGJ", "PRSS57")
draw("dots.png", DotPlot(ifnb, features = markers, cols = c("blue", "red"), dot.scale = 8, split.by = "stim") + RotatedAxis(), 1100, 900)

# See what the treatment changes in each type.
sums <- AggregateExpression(ifnb, group.by = c("seurat_annotations", "stim"), return.seurat = TRUE, verbose = FALSE)
known <- c("ISG15", "LY6E", "IFI6", "ISG20", "MX1", "IFIT2", "IFIT1", "CXCL10", "CCL8")
values <- LayerData(sums, layer = "data")[known, c("CD14 Mono_CTRL", "CD14 Mono_STIM", "CD4 Naive T_CTRL", "CD4 Naive T_STIM")]
save(data.frame(gene = known, mono_CTRL = values[, 1], mono_STIM = values[, 2], naive_CTRL = values[, 3], naive_STIM = values[, 4]), "sums.csv")
theme_set(theme_cowplot())
pair <- function(type) LabelPoints(CellScatter(sums, paste0(type, "_CTRL"), paste0(type, "_STIM"), highlight = known), points = known, repel = TRUE)
draw("before-and-after.png", pair("CD14 Mono") + pair("CD4 Naive T"))
ifnb$celltype.stim <- paste(ifnb$seurat_annotations, ifnb$stim, sep = "_")
Idents(ifnb) <- "celltype.stim"
found <- head(FindMarkers(ifnb, ident.1 = "B_STIM", ident.2 = "B_CTRL", verbose = FALSE), 15)
print(found)
save(data.frame(gene = rownames(found), avg_log2FC = found$avg_log2FC, pct.1 = found$pct.1, pct.2 = found$pct.2, p_val_adj = found$p_val_adj), "b_cells.csv")
draw("maps.png", FeaturePlot(ifnb, features = c("CD3D", "GNLY", "IFI6"), split.by = "stim", max.cutoff = 3, cols = c("grey", "red"), reduction = "umap"), 1000, 1000)
draw("violins.png", wrap_plots(VlnPlot(ifnb, features = c("LYZ", "ISG15", "CXCL10"), split.by = "stim", group.by = "seurat_annotations", pt.size = 0, combine = FALSE), ncol = 1), 1000, 1200)
