# From a count matrix to named groups of blood cells: the steps and settings of Seurat's guided clustering tutorial. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 700, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Load the counts.
untar("data/pbmc3k_filtered_gene_bc_matrices.tar.gz", exdir = "data")
pbmc.data <- Read10X(data.dir = "data/filtered_gene_bc_matrices/hg19")
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)
cat(nrow(pbmc), "genes in", ncol(pbmc), "cells\n")
print(as.matrix(pbmc.data[c("CD3D", "TCL1A", "MS4A1"), 1:10]))

# Keep the good cells.
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
qc <- data.frame(cell = colnames(pbmc), counts = pbmc$nCount_RNA, genes = pbmc$nFeature_RNA, percent_mt = pbmc$percent.mt)
print(head(qc, 5), row.names = FALSE)
save(head(qc, 5), "qc.csv")
draw("quality.png", VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3), 1300, 700)
draw("counts-and-mt.png", FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt"))
draw("counts-and-genes.png", FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA"))
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
cat(ncol(pbmc), "cells kept\n")

# Normalize and find the genes that vary.
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
top10 <- head(VariableFeatures(pbmc), 10)
spread <- HVFInfo(pbmc)[top10, ]
variable <- data.frame(gene = top10, mean = spread$mean, variance = spread$variance, standardized = spread$variance.standardized)
print(variable)
save(variable, "variable_genes.csv")
plot1 <- VariableFeaturePlot(pbmc)
draw("variable-genes.png", plot1)
draw("variable-genes-named.png", LabelPoints(plot = plot1, points = top10, repel = TRUE))

# Scale the data and find the components.
pbmc <- ScaleData(pbmc, features = rownames(pbmc), verbose = FALSE)
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc), verbose = FALSE)
print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
components <- data.frame(component = 1:20, stdev = Stdev(pbmc, "pca")[1:20])
save(components, "components.csv")
draw("loadings.png", VizDimLoadings(pbmc, dims = 1:2, reduction = "pca"), 1000, 800)
draw("pca.png", DimPlot(pbmc, reduction = "pca") + NoLegend(), 1000, 800)
draw("component-1.png", DimHeatmap(pbmc, dims = 1, cells = 500, balanced = TRUE), 900, 600)
draw("components-1-to-15.png", DimHeatmap(pbmc, dims = 1:15, cells = 500, balanced = TRUE), 900, 1500)
draw("elbow.png", ElbowPlot(pbmc), 1000, 600)

# Group the cells and draw the map.
pbmc <- FindNeighbors(pbmc, dims = 1:10, verbose = FALSE)
pbmc <- FindClusters(pbmc, resolution = 0.5, verbose = FALSE)
groups <- data.frame(group = levels(pbmc), cells = as.integer(table(Idents(pbmc))))
print(groups, row.names = FALSE)
save(groups, "groups.csv")
pbmc <- RunUMAP(pbmc, dims = 1:10, verbose = FALSE)
map <- data.frame(cell = colnames(pbmc), group = Idents(pbmc), x = Embeddings(pbmc, "umap")[, 1], y = Embeddings(pbmc, "umap")[, 2])
save(head(map, 10), "map.csv")
draw("map.png", DimPlot(pbmc, reduction = "umap"), 800, 800)

# Find the genes that mark each group.
top <- function(m, n) { m <- head(m, n); data.frame(gene = rownames(m), avg_log2FC = m$avg_log2FC, pct.1 = m$pct.1, pct.2 = m$pct.2, p_val = m$p_val, p_val_adj = m$p_val_adj) }
cluster2.markers <- FindMarkers(pbmc, ident.1 = 2, verbose = FALSE)
cluster5.markers <- FindMarkers(pbmc, ident.1 = 5, ident.2 = c(0, 3), verbose = FALSE)
print(top(cluster2.markers, 5)); print(top(cluster5.markers, 5))
save(top(cluster2.markers, 5), "markers_2.csv")
save(top(cluster5.markers, 5), "markers_5.csv")
pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, verbose = FALSE)
strong <- pbmc.markers %>% group_by(cluster) %>% dplyr::filter(avg_log2FC > 1)
best <- strong %>% summarise(strong = n(), first = paste(head(gene, 5), collapse = " "))
print(as.data.frame(best))
save(best, "markers_all.csv")
cluster0.markers <- FindMarkers(pbmc, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE, verbose = FALSE)
roc <- data.frame(gene = rownames(cluster0.markers), cluster0.markers)[1:5, c("gene", "myAUC", "power", "avg_log2FC")]
print(roc, row.names = FALSE)
save(roc, "markers_roc.csv")

# Draw the markers.
draw("violins.png", VlnPlot(pbmc, features = c("MS4A1", "CD79A")), 1000, 500)
draw("violins-of-counts.png", VlnPlot(pbmc, features = c("NKG7", "PF4"), layer = "counts", log = TRUE), 1000, 500)
draw("genes-on-the-map.png", FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A")), 1000, 800)
top10 <- strong %>% slice_head(n = 10) %>% ungroup()
draw("heatmap.png", DoHeatmap(pbmc, features = top10$gene) + NoLegend(), 1000, 800)

# Name the groups.
new.cluster.ids <- c("Naive CD4 T", "CD14+ Mono", "Memory CD4 T", "B", "CD8 T", "FCGR3A+ Mono", "NK", "DC", "Platelet")
names(new.cluster.ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new.cluster.ids)
draw("named.png", DimPlot(pbmc, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend(), 900, 500)
draw("for-print.png", DimPlot(pbmc, reduction = "umap", label = TRUE, label.size = 4.5) + xlab("UMAP 1") + ylab("UMAP 2") +
  theme(axis.title = element_text(size = 18), legend.text = element_text(size = 18)) + guides(colour = guide_legend(override.aes = list(size = 10))), 1200, 700)
