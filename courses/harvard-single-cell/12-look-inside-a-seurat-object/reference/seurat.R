# Look inside a Seurat object: its cells, genes, groups, assays, layers and components, and the plots it can draw. The course's own code, with the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(dplyr) })
set.seed(1234)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7, height = 5) { png(file, width * 100, height * 100, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

seurat_integrated <- readRDS("data/seurat_integrated.rds")
Idents(seurat_integrated) <- "integrated_snn_res.0.8"
seurat_integrated

# List the cells and the genes.
colnames(seurat_integrated) %>% head()
Cells(seurat_integrated) %>% head()
all(rownames(seurat_integrated@meta.data) == Cells(seurat_integrated))
Features(seurat_integrated) %>% head()
rownames(seurat_integrated) %>% head()
dim(seurat_integrated)

# Rename the groups.
Idents(seurat_integrated) %>% head()
seurat_integrated <- RenameIdents(object = seurat_integrated, "2" = "CD14+ monocytes", "4" = "CD14+ monocytes", "10" = "FCGR3A+ monocytes")
seurat_integrated$celltype <- Idents(seurat_integrated)
named <- seurat_integrated@meta.data %>% count(celltype, name = "cells") %>% arrange(desc(cells))
print(named)
save(named, "named.csv")

# Change the variable genes.
VariableFeatures(seurat_integrated) %>% head()
var_genes <- VariableFeatures(seurat_integrated)
var_genes <- var_genes[!startsWith(var_genes, "MT-")]
cat(length(VariableFeatures(seurat_integrated)), "variable genes,", length(var_genes), "without the mitochondrial ones\n")
VariableFeatures(seurat_integrated) <- var_genes

# Go through the assays and layers.
DefaultAssay(seurat_integrated)
assays <- do.call(rbind, lapply(Assays(seurat_integrated), function(a) data.frame(assay = a, genes = nrow(seurat_integrated[[a]]), cells = ncol(seurat_integrated[[a]]), layers = paste(Layers(seurat_integrated[[a]]), collapse = " "))))
print(assays)
save(assays[, c("assay", "genes", "cells")], "assays.csv")
DefaultAssay(seurat_integrated) <- "RNA"
LayerData(seurat_integrated, assay = "RNA", layer = "counts")[1:5, 1:5]
fetched <- FetchData(seurat_integrated, vars = c("rna_PTPRC", "integrated_PTPRC", "sample"), layer = "data")
fetched <- data.frame(cell = rownames(fetched), rna = fetched$rna_PTPRC, integrated = fetched$integrated_PTPRC, sample = fetched$sample)
print(head(fetched))
save(head(fetched), "ptprc.csv")

# Read the components and the map.
Embeddings(seurat_integrated, reduction = "pca")[1:5, 1:5]
Loadings(seurat_integrated, reduction = "pca")[1:5, 1:5]
weights <- Loadings(seurat_integrated, reduction = "pca")[1:5, 1:5]
save(data.frame(gene = rownames(weights), weights), "weights.csv")
Embeddings(seurat_integrated, reduction = "umap") %>% head()

# Draw the cells on the map.
draw("map.png", DimPlot(seurat_integrated) + ggtitle("Seurat clusters"))
draw("map_by_sample.png", DimPlot(seurat_integrated, group.by = "sample"))
draw("map_phase_split.png", DimPlot(seurat_integrated, split.by = "sample", group.by = "Phase"), 8)

# Draw genes on the map.
seurat_integrated <- NormalizeData(seurat_integrated, verbose = FALSE)
draw("genes.png", FeaturePlot(seurat_integrated, features = c("FCGR3A", "MS4A7")), 8)
draw("genes_ordered.png", FeaturePlot(seurat_integrated, reduction = "umap", features = c("FCGR3A", "MS4A7"), order = TRUE, min.cutoff = "q10"), 8)
Idents(seurat_integrated) <- "integrated_snn_res.0.8"
p <- FeaturePlot(seurat_integrated, reduction = "umap", features = "FCGR3A", order = TRUE, min.cutoff = "q10")
draw("gene_labelled.png", LabelClusters(p, id = "ident", fontface = "bold", size = 3, bg.colour = "white", bg.r = .2, force = 0))

# Compare two values, and two cells.
draw("scatter.png", FeatureScatter(seurat_integrated, feature1 = "MT-ND5", feature2 = "mitoRatio") + ggtitle("MitoRatio vs MT-ND5 expression"))
cell1 <- Cells(seurat_integrated)[1]
cell2 <- Cells(seurat_integrated)[2]
seurat_integrated@meta.data %>% subset(cells %in% c(cell1, cell2)) %>% select(sample, celltype)
draw("two_cells.png", CellScatter(seurat_integrated, cell1 = cell1, cell2 = cell2))
two <- LayerData(seurat_integrated, layer = "data")[, c(cell1, cell2)]
pair <- data.frame(what = c("genes seen in the first", "genes seen in the second", "genes seen in both", "correlation"), value = c(sum(two[, 1] > 0), sum(two[, 2] > 0), sum(two[, 1] > 0 & two[, 2] > 0), cor(two[, 1], two[, 2])))
print(pair)
save(pair, "pair.csv")

# Compare the groups.
draw("violins.png", VlnPlot(seurat_integrated, c("CD14", "CD79A")), 9)
draw("violins_sample.png", VlnPlot(seurat_integrated, c("IFIT1", "CD53", "CD52", "CXCL8"), group.by = "sample", ncol = 2, pt.size = 0))
draw("ridges.png", RidgePlot(seurat_integrated, "CD3D", assay = "RNA") + NoLegend())
DefaultAssay(seurat_integrated) <- "integrated"
png("component_heatmap.png", 700, 500, res = 100, type = "cairo"); DimHeatmap(seurat_integrated, nfeatures = 10); invisible(dev.off())
markers <- c("CD14", "FCGR3A", "FCER1A", "IL3RA", "CD79A", "CD3D")
draw("heatmap.png", DoHeatmap(seurat_integrated, features = markers), 8)
