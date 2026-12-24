# Check whether groups of cells come from the samples, the cell cycle or poor cells, and name some of them by known genes. The course's own code, with the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2); library(cowplot) })
set.seed(1234)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7, height = 5) { png(file, width * 100, height * 100, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

seurat_integrated <- readRDS("data/seurat_integrated.rds")
Idents(seurat_integrated) <- "integrated_snn_res.0.8"
seurat_integrated

# Look at each sample.
draw("map_by_sample.png", DimPlot(seurat_integrated, label = TRUE, split.by = "sample") + NoLegend(), 10)
n_cells <- seurat_integrated@meta.data %>% count(sample, integrated_snn_res.0.8)
per_group <- n_cells %>% group_by(group = integrated_snn_res.0.8) %>% summarise(ctrl = sum(n[sample == "ctrl"]), stim = sum(n[sample == "stim"]), share_stim = stim / (ctrl + stim))
print(as.data.frame(per_group))
save(per_group, "cells.csv")
draw("cells_per_group.png", ggplot(n_cells, aes(x = integrated_snn_res.0.8, y = n, fill = sample)) +
  geom_bar(position = position_dodge(), stat = "identity") + theme_classic() +
  geom_text(aes(label = n), vjust = -.2, position = position_dodge(1)), 15)
draw("share_per_group.png", ggplot(seurat_integrated@meta.data) +
  geom_bar(aes(x = integrated_snn_res.0.8, fill = sample), position = position_fill()) + theme_classic())

# Look at the cell cycle.
draw("map_by_phase.png", DimPlot(seurat_integrated, label = TRUE, split.by = "Phase") + NoLegend(), 15)

# Look at the quality of the cells.
metrics <- c("nCount_RNA", "nFeature_RNA", "S.Score", "G2M.Score", "mitoRatio")
draw("metrics.png", FeaturePlot(seurat_integrated, reduction = "umap", features = metrics, pt.size = 0.4, order = TRUE, min.cutoff = "q10", label = TRUE), 9, 9)
medians <- seurat_integrated@meta.data %>% group_by(group = integrated_snn_res.0.8) %>% summarise(molecules = median(nCount_RNA), genes = median(nFeature_RNA), mito = median(mitoRatio))
print(as.data.frame(medians))
save(medians, "quality.csv")
draw("genes_per_group.png", ggplot(seurat_integrated@meta.data) +
  geom_boxplot(aes(x = integrated_snn_res.0.8, y = nFeature_RNA, fill = integrated_snn_res.0.8)) + theme_classic() + NoLegend())

# Look at the components.
pc_data <- FetchData(seurat_integrated, vars = c(paste0("PC_", 1:16), "integrated_snn_res.0.8", "umap_1", "umap_2"))
umap_label <- pc_data %>% group_by(integrated_snn_res.0.8) %>% summarise(x = mean(umap_1), y = mean(umap_2), .groups = "drop")
plots <- list()
for (pc in paste0("PC_", 1:16)) {
  plots[[pc]] <- ggplot(pc_data, aes(x = umap_1, y = umap_2)) + geom_point(aes(color = .data[[pc]]), alpha = 0.7) +
    scale_color_gradient(low = "grey90", high = "blue") +
    geom_text(data = umap_label, aes(x = x, y = y, label = integrated_snn_res.0.8), color = "black") +
    theme_bw() + theme(legend.position = "none") + ggtitle(pc)
}
draw("components.png", plot_grid(plotlist = plots, ncol = 4), 10, 10)
draw("component_2.png", plots[["PC_2"]])
print(seurat_integrated[["pca"]], dims = 1:5, nfeatures = 5)
ends <- lapply(1:5, function(k) TopFeatures(seurat_integrated[["pca"]], dim = k, nfeatures = 10, balanced = TRUE))
save(data.frame(component = paste0("PC_", 1:5), positive = sapply(ends, function(e) paste(e$positive, collapse = " ")), negative = sapply(ends, function(e) paste(e$negative, collapse = " "))), "genes.csv")

# Look at known genes.
DefaultAssay(seurat_integrated) <- "RNA"
seurat_integrated <- NormalizeData(seurat_integrated, verbose = FALSE)
draw("map.png", DimPlot(object = seurat_integrated, reduction = "umap", label = TRUE) + NoLegend())
markers <- list()
markers[["CD14+ monocytes"]] <- c("CD14", "LYZ")
markers[["FCGR3A+ monocyte"]] <- c("FCGR3A", "MS4A7")
markers[["Macrophages"]] <- c("MARCO", "ITGAM", "ADGRE1")
markers[["Conventional dendritic"]] <- c("FCER1A", "CST3")
markers[["Plasmacytoid dendritic"]] <- c("IL3RA", "GZMB", "SERPINF1", "ITM2C")
files <- c("cd14", "fcgr3a", "macrophages", "conventional", "plasmacytoid")
for (k in 1:5) draw(paste0(files[k], ".png"), FeaturePlot(seurat_integrated, reduction = "umap", features = markers[[k]], order = TRUE, min.cutoff = "q10", label = TRUE), if (k == 2) 7 else 8)
draw("macrophages_violin.png", VlnPlot(seurat_integrated, markers[["Macrophages"]], ncol = 1), 7, 6)
draw("conventional_violin.png", VlnPlot(seurat_integrated, markers[["Conventional dendritic"]], ncol = 1), 7, 6)

# Draw all of them at once.
dots <- DotPlot(seurat_integrated, markers, assay = "RNA")
draw("dots.png", dots, 15)
d <- dots$data
wide <- as.data.frame(sapply(c("CD14", "LYZ", "FCGR3A", "MS4A7", "FCER1A", "CST3", "IL3RA", "GZMB"), function(g) d$pct.exp[d$features.plot == g]))
wide <- cbind(group = levels(d$id), wide)
print(wide)
save(wide, "percent.csv")
strongest <- d[d$avg.exp.scaled == 2.5, ]
strongest <- data.frame(gene = strongest$features.plot, group = strongest$id, mean = strongest$avg.exp, percent = strongest$pct.exp)
print(strongest)
save(strongest, "strongest.csv")
