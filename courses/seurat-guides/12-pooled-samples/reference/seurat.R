# Pooled samples told apart by their hashtags: Seurat's guide to cell hashing. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 900, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
calls <- function(object) data.frame(cell = colnames(object), first = object$HTO_maxID, margin = object$HTO_margin, kind = object$HTO_classification.global, call = object$HTO_classification)
counted <- function(x, name) { t <- as.data.frame(table(x), responseName = "cells"); names(t)[1] <- name; t }

# Load the cells of eight donors and their tags.
unzip("data/hashing.zip", exdir = "data")
pbmc.umis <- readRDS("data/pbmc_umi_mtx.rds")
pbmc.htos <- readRDS("data/pbmc_hto_mtx.rds")
joint.bcs <- intersect(colnames(pbmc.umis), colnames(pbmc.htos))
pbmc.umis <- pbmc.umis[, joint.bcs]
pbmc.htos <- as.matrix(pbmc.htos[, joint.bcs])
cat(nrow(pbmc.umis), "genes and", nrow(pbmc.htos), "tags in", length(joint.bcs), "cells\n")
pbmc.hashtag <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(pbmc.umis), sparse = TRUE))
pbmc.hashtag <- NormalizeData(pbmc.hashtag, verbose = FALSE)
pbmc.hashtag[["HTO"]] <- CreateAssay5Object(counts = pbmc.htos)
pbmc.hashtag <- NormalizeData(pbmc.hashtag, assay = "HTO", normalization.method = "CLR", verbose = FALSE)

# Give each cell back to its donor.
pbmc.hashtag <- HTODemux(pbmc.hashtag, assay = "HTO", positive.quantile = 0.99)
print(table(pbmc.hashtag$HTO_classification.global))
save(calls(pbmc.hashtag), "calls.csv")
save(counted(pbmc.hashtag$hash.ID, "sample"), "samples.csv")

# Check the calls.
Idents(pbmc.hashtag) <- "HTO_maxID"
draw("ridges.png", RidgePlot(pbmc.hashtag, assay = "HTO", features = rownames(pbmc.hashtag[["HTO"]])[1:2], ncol = 2))
draw("two-tags.png", FeatureScatter(pbmc.hashtag, feature1 = "hto_HTO-A", feature2 = "hto_HTO-B"), 900, 800)
Idents(pbmc.hashtag) <- "HTO_classification.global"
draw("counts.png", VlnPlot(pbmc.hashtag, features = "nCount_RNA", pt.size = 0.1, log = TRUE), 1000)
depth <- aggregate(list(median_count = pbmc.hashtag$nCount_RNA), list(kind = pbmc.hashtag$HTO_classification.global), median)
save(depth, "depth.csv")

# Draw a map of the tags.
pbmc.hashtag.subset <- subset(pbmc.hashtag, idents = "Negative", invert = TRUE)
DefaultAssay(pbmc.hashtag.subset) <- "HTO"
pbmc.hashtag.subset <- ScaleData(pbmc.hashtag.subset, features = rownames(pbmc.hashtag.subset), verbose = FALSE)
pbmc.hashtag.subset <- suppressWarnings(RunPCA(pbmc.hashtag.subset, features = rownames(pbmc.hashtag.subset), approx = FALSE, verbose = FALSE))
pbmc.hashtag.subset <- RunTSNE(pbmc.hashtag.subset, dims = 1:8, perplexity = 100)
save(data.frame(component = 1:8, stdev = Stdev(pbmc.hashtag.subset, "pca")), "tag_components.csv")
draw("tag-map.png", DimPlot(pbmc.hashtag.subset))
set.seed(1)
draw("tag-heatmap.png", HTOHeatmap(pbmc.hashtag, assay = "HTO", ncells = 5000), 1200)

# Group the single cells by their genes.
pbmc.singlet <- subset(pbmc.hashtag, idents = "Singlet")
pbmc.singlet <- FindVariableFeatures(pbmc.singlet, selection.method = "mean.var.plot", verbose = FALSE)
cat(length(VariableFeatures(pbmc.singlet)), "variable genes\n")
pbmc.singlet <- ScaleData(pbmc.singlet, features = VariableFeatures(pbmc.singlet), verbose = FALSE)
pbmc.singlet <- RunPCA(pbmc.singlet, features = VariableFeatures(pbmc.singlet), verbose = FALSE)
pbmc.singlet <- FindNeighbors(pbmc.singlet, reduction = "pca", dims = 1:10, verbose = FALSE)
pbmc.singlet <- FindClusters(pbmc.singlet, resolution = 0.6, verbose = FALSE)
pbmc.singlet <- RunTSNE(pbmc.singlet, reduction = "pca", dims = 1:10)
mix <- as.data.frame(table(pbmc.singlet$seurat_clusters, pbmc.singlet$HTO_classification))
save(data.frame(group_and_donor = paste(mix$Var1, mix$Var2), cells = mix$Freq), "groups.csv")
draw("donors.png", DimPlot(pbmc.singlet, group.by = "HTO_classification"))

# Do it with twelve samples of four cell lines.
hto12.umis <- readRDS("data/hto12_umi_mtx.rds")
hto12.htos <- readRDS("data/hto12_hto_mtx.rds")
cells.use <- intersect(rownames(hto12.htos), colnames(hto12.umis))
hto12 <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(hto12.umis[, cells.use]), sparse = TRUE), min.features = 300)
hto12[["HTO"]] <- CreateAssay5Object(counts = t(x = hto12.htos[colnames(hto12), 1:12]))
hto12 <- NormalizeData(hto12, verbose = FALSE)
hto12 <- NormalizeData(hto12, assay = "HTO", normalization.method = "CLR", verbose = FALSE)
hto12 <- HTODemux(hto12, assay = "HTO", positive.quantile = 0.99)
print(table(hto12$HTO_classification.global))
save(calls(hto12), "calls_lines.csv")
draw("lines-ridges.png", RidgePlot(hto12, assay = "HTO", features = c("HEK-A", "K562-B", "KG1-A", "THP1-C"), ncol = 2), 900, 1000)
set.seed(1)
draw("lines-heatmap.png", HTOHeatmap(hto12, assay = "HTO"), 1200)
hto12 <- subset(hto12, idents = "Negative", invert = TRUE)
hto12 <- FindVariableFeatures(hto12, selection.method = "mean.var.plot", verbose = FALSE)
hto12 <- ScaleData(hto12, features = VariableFeatures(hto12), verbose = FALSE)
hto12 <- RunPCA(hto12, verbose = FALSE)
hto12 <- RunTSNE(hto12, dims = 1:5, perplexity = 100)
save(data.frame(component = 1:5, stdev = Stdev(hto12, "pca")[1:5]), "line_components.csv")
draw("lines-map.png", DimPlot(hto12) + NoLegend())
if (nzchar(Sys.getenv("KEEP"))) { w <- function(m, f) write.table(m, f, sep = ",", row.names = FALSE, col.names = FALSE); w(Embeddings(pbmc.hashtag.subset, "tsne"), "k_t1.csv"); w(Embeddings(pbmc.singlet, "tsne"), "k_t2.csv"); w(Embeddings(hto12, "tsne"), "k_t3.csv") }
