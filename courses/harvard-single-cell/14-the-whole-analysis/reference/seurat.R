# From raw counts to named types of cell: the whole analysis in one program. The course's own steps, with the naming rule and the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
set.seed(1234)
options(future.globals.maxSize = 8000 * 1024^2)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7) { png(file, width * 100, 500, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Keep the good cells.
samples <- c("ctrl", "stim")
load_sample <- function(s) CreateSeuratObject(Read10X(paste0("data/", s, "_raw_feature_bc_matrix")), project = s, min.features = 100)
merged <- JoinLayers(merge(load_sample("ctrl"), load_sample("stim"), add.cell.ids = samples))
merged$sample <- merged$orig.ident
merged$log10GenesPerUMI <- log10(merged$nFeature_RNA) / log10(merged$nCount_RNA)
merged$mitoRatio <- PercentageFeatureSet(merged, pattern = "^MT-") / 100
good <- subset(merged, subset = nCount_RNA >= 500 & nFeature_RNA >= 250 & log10GenesPerUMI > 0.80 & mitoRatio < 0.20)
counts <- GetAssayData(good, layer = "counts")
filtered_seurat <- CreateSeuratObject(counts[Matrix::rowSums(counts > 0) >= 10, ], meta.data = good@meta.data)
kept <- data.frame(sample = samples, before = as.integer(table(merged$sample)[samples]), after = as.integer(table(filtered_seurat$sample)[samples]))
print(kept)
save(kept, "kept.csv")

# Normalize each sample and join the two.
split_seurat <- SplitObject(filtered_seurat, split.by = "sample")
split_seurat <- lapply(split_seurat, SCTransform, vars.to.regress = "mitoRatio", vst.flavor = "v2", verbose = FALSE)
integ_features <- SelectIntegrationFeatures(object.list = split_seurat, nfeatures = 3000)
split_seurat <- PrepSCTIntegration(object.list = split_seurat, anchor.features = integ_features)
integ_anchors <- FindIntegrationAnchors(object.list = split_seurat, normalization.method = "SCT", anchor.features = integ_features, verbose = FALSE)
seurat_integrated <- IntegrateData(anchorset = integ_anchors, normalization.method = "SCT", verbose = FALSE)
cat(ncol(seurat_integrated), "cells joined\n")

# Group the cells and draw the map.
seurat_integrated <- RunPCA(seurat_integrated, verbose = FALSE)
seurat_integrated <- FindNeighbors(seurat_integrated, dims = 1:40, verbose = FALSE)
seurat_integrated <- RunUMAP(seurat_integrated, reduction = "pca", dims = 1:40, seed.use = 1234, verbose = FALSE)
seurat_integrated <- FindClusters(seurat_integrated, algorithm = 4, resolution = 0.8, random.seed = 1234, verbose = FALSE)
seurat_integrated$groups <- Idents(seurat_integrated)
cat(nlevels(seurat_integrated$groups), "groups\n")
draw("groups.png", DimPlot(seurat_integrated, group.by = "groups", reduction = "umap", label = TRUE, label.size = 6))

# Name each group from genes that are known.
known <- list("CD4+ T cells" = c("CD3D", "IL7R", "CCR7"), "CD8+ T cells" = c("CD3D", "CD8A"), "NK cells" = c("GNLY", "NKG7"),
  "B cells" = c("CD79A", "MS4A1"), "CD14+ monocytes" = c("CD14", "LYZ"), "FCGR3A+ monocytes" = c("FCGR3A", "MS4A7"),
  "Conventional dendritic cells" = c("FCER1A", "CST3"), "Plasmacytoid dendritic cells" = c("IL3RA", "GZMB", "SERPINF1", "ITM2C"),
  "Megakaryocytes" = "PPBP", "Stressed cells" = c("HSPH1", "HSPE1", "DNAJB1"))
DefaultAssay(seurat_integrated) <- "RNA"
seurat_integrated[["RNA"]] <- JoinLayers(seurat_integrated[["RNA"]])
seurat_integrated <- NormalizeData(seurat_integrated, verbose = FALSE)
dots <- DotPlot(seurat_integrated, unique(unlist(known)))$data
level <- tapply(dots$avg.exp.scaled, list(dots$id, dots$features.plot), mean)
type_of <- apply(sapply(known, function(genes) rowMeans(level[, genes, drop = FALSE])), 1, function(s) names(known)[which.max(s)])
seurat_integrated$celltype <- factor(unname(type_of[as.character(seurat_integrated$groups)]), levels = names(known))
cells <- as.data.frame.matrix(table(seurat_integrated$celltype, seurat_integrated$sample))
cells <- data.frame(celltype = rownames(cells), ctrl = cells$ctrl, stim = cells$stim)
print(cells)
save(cells, "types.csv")
seurat_integrated$celltype <- droplevels(seurat_integrated$celltype)
Idents(seurat_integrated) <- "celltype"
draw("named.png", DimPlot(seurat_integrated, reduction = "umap", label = TRUE, label.size = 3, repel = TRUE), 9)

# Check the names with the strongest markers.
markers <- FindAllMarkers(seurat_integrated, assay = "RNA", only.pos = TRUE, logfc.threshold = 0.25, verbose = FALSE)
best <- markers %>% filter(!grepl("^(RPL|RPS)", gene)) %>% group_by(celltype = cluster) %>% slice_head(n = 5) %>% summarise(markers = paste(gene, collapse = " "))
print(as.data.frame(best))
save(best, "best.csv")
