# Ways to look at genes and groups of cells: the plots of Seurat's visualization guide. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 700, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Load the finished object.
set.seed(42)
untar("data/pbmc3k.SeuratData_3.1.4.tar.gz", files = "pbmc3k.SeuratData/data/pbmc3k.final.rda", exdir = "data")
load("data/pbmc3k.SeuratData/data/pbmc3k.final.rda")
pbmc <- UpdateSeuratObject(pbmc3k.final)
pbmc[["RNA"]] <- as(pbmc[["RNA"]], Class = "Assay5")
pbmc <- ScaleData(FindVariableFeatures(NormalizeData(pbmc, verbose = FALSE), verbose = FALSE), verbose = FALSE)
pbmc$groups <- sample(c("group1", "group2"), size = ncol(pbmc), replace = TRUE)
features <- c("LYZ", "CCL5", "IL32", "PTPRCAP", "FCGR3A", "PF4")
cells <- as.data.frame.matrix(table(Idents(pbmc), pbmc$groups))
cells <- data.frame(type = rownames(cells), group1 = cells$group1, group2 = cells$group2)
print(cells)
save(cells, "cells.csv")

# Compare one gene between the groups in five ways.
draw("ridges.png", RidgePlot(pbmc, features = features, ncol = 2), 700, 1100)
draw("violins.png", VlnPlot(pbmc, features = features), 700, 1100)
draw("maps.png", FeaturePlot(pbmc, features = features), 700, 1100)
dots <- DotPlot(pbmc, features = features)
draw("dots.png", dots + RotatedAxis())
levels <- data.frame(row = paste(dots$data$id, dots$data$features.plot), mean = dots$data$avg.exp, percent = dots$data$pct.exp, scaled = dots$data$avg.exp.scaled)
save(levels, "levels.csv")
set.seed(1)
few <- subset(pbmc, downsample = 100)
save(data.frame(cell = head(colnames(few), 10)), "chosen.csv")
draw("heatmap.png", DoHeatmap(few, features = features, size = 3))

# Change what the colours of a map show.
draw("one-gene.png", FeaturePlot(pbmc, features = "MS4A1"))
draw("more-contrast.png", FeaturePlot(pbmc, features = "MS4A1", min.cutoff = 1, max.cutoff = 3))
draw("quantiles.png", FeaturePlot(pbmc, features = c("MS4A1", "PTPRCAP"), min.cutoff = "q10", max.cutoff = "q90"), 700, 400)
draw("two-genes.png", FeaturePlot(pbmc, features = c("MS4A1", "CD79A"), blend = TRUE), 1400, 400)
draw("split-maps.png", FeaturePlot(pbmc, features = c("MS4A1", "CD79A"), split.by = "groups"))

# Split a plot by a second label.
draw("split-violins.png", VlnPlot(pbmc, features = "percent.mt", split.by = "groups"))
draw("split-dots.png", DotPlot(pbmc, features = features, split.by = "groups") + RotatedAxis())
draw("umap.png", DimPlot(pbmc))
no.umap <- pbmc
no.umap[["umap"]] <- NULL
draw("pca.png", DimPlot(no.umap) + RotatedAxis())
draw("large-heatmap.png", DoHeatmap(pbmc, features = VariableFeatures(pbmc)[1:100], cells = 1:500, size = 4, angle = 90) + NoLegend(), 1100, 1500)

# Change the look.
baseplot <- DimPlot(pbmc, reduction = "umap")
draw("titled.png", baseplot + labs(title = "Clustering of 2,700 PBMCs"), 700, 600)
draw("dark.png", baseplot + DarkTheme(), 700, 600)
draw("large-titles.png", baseplot + FontSize(x.title = 20, y.title = 20) + NoLegend(), 700, 600)
draw("dark-large.png", baseplot + DarkTheme() + theme(axis.title = element_text(size = 18), legend.text = element_text(size = 18)) +
  guides(colour = guide_legend(override.aes = list(size = 10))), 700, 600)

# Name groups and single cells.
plot <- DimPlot(pbmc, reduction = "pca") + NoLegend()
draw("named-groups.png", LabelClusters(plot = plot, id = "ident"))
top <- TopCells(object = pbmc[["pca"]])
save(data.frame(cell = top), "top_cells.csv")
draw("named-cells.png", LabelPoints(plot = plot, points = top, repel = TRUE))
plot2 <- FeatureScatter(pbmc, feature1 = "LYZ", feature2 = "CCL5")
draw("genes-together.png", plot2)

# Test a group you chose by hand.
umap <- Embeddings(pbmc, "umap")
near <- function(name) { m <- colMeans(umap[Idents(pbmc) == name, ]); sqrt(colSums((t(umap) - m)^2)) }
chosen <- names(which(Idents(pbmc) %in% c("DC", "CD14+ Mono") & near("DC") < 2))
cat(length(chosen), "cells chosen\n")
pbmc <- RenameIdents(pbmc, "DC" = "CD14+ Mono")
Idents(pbmc, cells = chosen) <- "NewCells"
found <- FindMarkers(pbmc, ident.1 = "NewCells", ident.2 = "CD14+ Mono", min.diff.pct = 0.3, only.pos = TRUE, verbose = FALSE)
found <- head(data.frame(gene = rownames(found), avg_log2FC = found$avg_log2FC, pct.1 = found$pct.1, pct.2 = found$pct.2, p_val_adj = found$p_val_adj), 6)
print(found)
save(found, "new_cells.csv")
