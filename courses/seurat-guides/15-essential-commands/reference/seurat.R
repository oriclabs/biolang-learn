# The commands of everyday work: Seurat's list of essential commands. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 700, height = 600) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
sizes <- function(groups) { t <- as.data.frame(table(groups)); data.frame(group = as.character(t$groups), cells = t$Freq) }
load_data <- function(name, file) { inside <- paste0(name, ".SeuratData/data/", name, ".rda"); untar(file.path("data", file), files = inside, exdir = "data"); space <- new.env(); load(file.path("data", inside), space); object <- suppressWarnings(UpdateSeuratObject(space[[ls(space)[1]]])); object[["RNA"]] <- suppressWarnings(as(object[["RNA"]], Class = "Assay5")); object }

# Run the standard steps, with either way of normalizing.
pbmc <- load_data("pbmc3k", "pbmc3k.SeuratData_3.1.4.tar.gz")
pbmc <- NormalizeData(pbmc, verbose = FALSE)
pbmc <- ScaleData(FindVariableFeatures(pbmc, verbose = FALSE), verbose = FALSE)
pbmc <- FindNeighbors(RunPCA(pbmc, verbose = FALSE), dims = 1:30, verbose = FALSE)
pbmc <- RunUMAP(FindClusters(pbmc, verbose = FALSE), dims = 1:30, verbose = FALSE)
save(sizes(pbmc$seurat_clusters), "groups.csv")
draw("map.png", DimPlot(pbmc, reduction = "umap"))
simple <- pbmc
pbmc <- SCTransform(pbmc, verbose = FALSE)
pbmc <- FindNeighbors(RunPCA(pbmc, verbose = FALSE), dims = 1:30, verbose = FALSE)
pbmc <- RunUMAP(FindClusters(pbmc, verbose = FALSE), dims = 1:30, verbose = FALSE)
save(sizes(pbmc$seurat_clusters), "groups_sct.csv")
draw("map-sct.png", DimPlot(pbmc, reduction = "umap"))

# Look into the object.
values <- FetchData(pbmc, vars = c("PC_1", "nFeature_RNA", "MS4A1"), layer = "counts")
print(head(values, 5))
save(data.frame(cell = rownames(values)[1:10], PC_1 = values$PC_1[1:10], nFeature_RNA = values$nFeature_RNA[1:10], MS4A1 = values$MS4A1[1:10]), "values.csv")
Idents(pbmc) <- "seurat_annotations"
save(sizes(Idents(pbmc)), "types.csv")
pbmc <- RenameIdents(pbmc, "Naive CD4 T" = "T Helper cells", "Memory CD4 T" = "T Helper cells")
helper <- sum(Idents(pbmc) == "T Helper cells", na.rm = TRUE)
Idents(pbmc) <- "seurat_annotations"

# Choose cells, split and merge.
count <- function(what, object) data.frame(what = what, cells = ncol(object))
chosen <- rbind(count("B cells", subset(pbmc, idents = "B")), count("all but two types", subset(pbmc, idents = c("Naive CD4 T", "CD8 T"), invert = TRUE)), count("MS4A1 over 1.5", subset(pbmc, subset = MS4A1 > 1.5)), count("MS4A1 over 1.5 and PC_2 over 5", subset(pbmc, subset = MS4A1 > 1.5 & PC_2 > 5)), count("B cells with MS4A1 over 1.5", subset(pbmc, subset = MS4A1 > 1.5, idents = "B")), count("at most 100 of each type", subset(subset(pbmc, cells = Cells(pbmc)[!is.na(Idents(pbmc))]), downsample = 100)), data.frame(what = "T helper cells after renaming", cells = helper))
print(chosen)
save(chosen, "chosen.csv")
ifnb <- load_data("ifnb", "ifnb.SeuratData_3.1.0.tar.gz")
parts <- SplitObject(ifnb, split.by = "stim")
merged <- JoinLayers(merge(x = parts$CTRL, y = parts$STIM))
save(data.frame(what = c("CTRL", "STIM", "merged"), cells = c(ncol(parts$CTRL), ncol(parts$STIM), ncol(merged)), counts = c(sum(LayerData(parts$CTRL, "counts")), sum(LayerData(parts$STIM, "counts")), sum(LayerData(merged, "counts")))), "parts.csv")
bulk <- AggregateExpression(ifnb, group.by = c("stim", "seurat_annotations"), return.seurat = TRUE, verbose = FALSE)
sums <- LayerData(bulk, "counts")
save(data.frame(sample = colnames(sums), counts = unname(colSums(as.matrix(sums))), ISG15 = as.numeric(sums["ISG15", ])), "sums.csv")

# Draw the common plots.
draw("components.png", DimPlot(pbmc, reduction = "pca"), 750)
draw("gene.png", FeaturePlot(pbmc, features = "MS4A1"))
draw("scatter.png", FeatureScatter(pbmc, feature1 = "MS4A1", feature2 = "PC_1") + FeatureScatter(pbmc, feature1 = "MS4A1", feature2 = "CD3D"), 1300, 500)
draw("cells.png", CellScatter(pbmc, cell1 = "AGTCTACTAGGGTG", cell2 = "CACAGATGGTTTCT"))
draw("violins.png", VlnPlot(pbmc, features = c("LYZ", "CCL5", "IL32")), 1300, 600)
draw("ridges.png", RidgePlot(pbmc, features = c("LYZ", "CCL5", "IL32")), 1500, 900)
draw("two-genes.png", FeaturePlot(pbmc, features = c("MS4A1", "CD79A"), blend = TRUE), 1500, 450)
draw("titled.png", DimPlot(pbmc) + labs(title = "2,700 PBMCs clustered using Seurat and viewed\non a two-dimensional UMAP"), 750)
draw("dark.png", DimPlot(pbmc) + DarkTheme(), 750)

# Use genes and proteins side by side.
cbmc <- load_data("cbmc", "cbmc.SeuratData_3.1.4.tar.gz")
cbmc <- NormalizeData(NormalizeData(cbmc, assay = "RNA", verbose = FALSE), assay = "ADT", normalization.method = "CLR", verbose = FALSE)
both <- FetchData(cbmc, vars = c("rna_CD3E", "adt_CD3"))
save(data.frame(cell = rownames(both)[1:10], CD3E = both[1:10, 1], CD3 = both[1:10, 2]), "both.csv")
draw("protein.png", FeatureScatter(cbmc, feature1 = "rna_CD3E", feature2 = "adt_CD3"), 750, 600)
