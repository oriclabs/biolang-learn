# Normalization with SCTransform, as Seurat's guide does it. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 700, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Load the counts.
untar("data/pbmc3k_filtered_gene_bc_matrices.tar.gz", exdir = "data")
pbmc <- CreateSeuratObject(counts = Read10X("data/filtered_gene_bc_matrices/hg19"))
print(dim(pbmc))

# Normalize with a model of each gene.
pbmc <- PercentageFeatureSet(pbmc, pattern = "^MT-", col.name = "percent.mt")
pbmc <- SCTransform(pbmc, vars.to.regress = "percent.mt", verbose = FALSE)
spread <- HVFInfo(pbmc, assay = "SCT")
top <- head(VariableFeatures(pbmc), 10)
model <- data.frame(gene = top, mean = spread[top, "gmean"], variance = spread[top, "variance"], residual_variance = spread[top, "residual_variance"])
print(model)
save(model, "variable_genes.csv")
cell <- colnames(pbmc)[1:5]
corrected <- data.frame(cell = cell, before = pbmc$nCount_RNA[cell], after = pbmc$nCount_SCT[cell], LYZ = pbmc[["SCT"]]$counts["LYZ", cell], LYZ_residual = pbmc[["SCT"]]$scale.data["LYZ", cell])
print(corrected)
save(corrected, "corrected.csv")

# Group the cells and draw the map.
pbmc <- RunPCA(pbmc, verbose = FALSE)
pbmc <- RunUMAP(pbmc, dims = 1:30, verbose = FALSE)
pbmc <- FindNeighbors(pbmc, dims = 1:30, verbose = FALSE)
pbmc <- FindClusters(pbmc, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(pbmc, "pca")[1:20]), "components.csv")
groups <- data.frame(group = levels(pbmc), cells = as.vector(table(Idents(pbmc))))
print(groups)
save(groups, "groups.csv")
save(data.frame(cell = colnames(pbmc)[1:10], group = Idents(pbmc)[1:10]), "cells.csv")
draw("map.png", DimPlot(pbmc, label = TRUE))

# Look at the known genes.
draw("violins.png", VlnPlot(pbmc, features = c("CD8A", "GZMK", "CCL5", "S100A4", "ANXA1", "CCR7", "ISG15", "CD3D"), pt.size = 0.2, ncol = 4), 1200, 700)
draw("t-cells.png", FeaturePlot(pbmc, features = c("CD8A", "GZMK", "CCL5", "S100A4", "ANXA1", "CCR7"), pt.size = 0.2, ncol = 3), 1000, 600)
draw("other-cells.png", FeaturePlot(pbmc, features = c("CD3D", "ISG15", "TCL1A", "FCER2", "XCL1", "FCGR3A"), pt.size = 0.2, ncol = 3), 1000, 600)
means <- AverageExpression(pbmc, assays = "SCT", features = c("CD8A", "GZMK", "CCR7", "S100A4", "TCL1A", "FCER2", "XCL1", "FCGR3A"))$SCT
means <- data.frame(gene = rownames(means), as.matrix(means), row.names = NULL)
print(means)
save(means, "means.csv")
