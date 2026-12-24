# Normalize the good cells, look at what sets them apart, and run SCTransform on each sample. The course's own code, with the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7) { png(file, width * 100, 500, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

samples <- c("ctrl", "stim")
load_sample <- function(s) CreateSeuratObject(Read10X(paste0("data/", s, "_raw_feature_bc_matrix")), project = s, min.features = 100)
merged <- JoinLayers(merge(load_sample("ctrl"), load_sample("stim"), add.cell.ids = samples))
merged$sample <- merged$orig.ident
merged$log10GenesPerUMI <- log10(merged$nFeature_RNA) / log10(merged$nCount_RNA)
merged$mitoRatio <- PercentageFeatureSet(merged, pattern = "^MT-") / 100
good <- subset(merged, subset = nCount_RNA >= 500 & nFeature_RNA >= 250 & log10GenesPerUMI > 0.80 & mitoRatio < 0.20)
counts <- GetAssayData(good, layer = "counts")
filtered_seurat <- CreateSeuratObject(counts[Matrix::rowSums(counts > 0) >= 10, ], meta.data = good@meta.data)
filtered_seurat

# Normalize the counts.
seurat_phase <- NormalizeData(filtered_seurat, verbose = FALSE)

# Find the most variable genes.
seurat_phase <- FindVariableFeatures(seurat_phase, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
top_genes <- VariableFeatures(seurat_phase)[1:15]
info <- HVFInfo(seurat_phase)[top_genes, ]
top <- data.frame(gene = top_genes, mean = info$mean, variance = info$variance, standardized = info$variance.standardized)
print(top)
save(top, "variable_genes.csv")
set.seed(42)
draw("variable_genes.png", suppressMessages(LabelPoints(plot = VariableFeaturePlot(seurat_phase), points = top_genes, repel = TRUE)))

# Run the principal component analysis.
seurat_phase <- ScaleData(seurat_phase, verbose = FALSE)
seurat_phase <- RunPCA(seurat_phase, verbose = FALSE)
components <- data.frame(component = 1:10, sd = Stdev(seurat_phase, "pca")[1:10])
print(components)
save(components, "components.csv")
draw("pca_sample.png", DimPlot(seurat_phase, reduction = "pca", group.by = "sample"))

# Score the cell cycle.
load("data/cycle.rda")
seurat_phase <- CellCycleScoring(seurat_phase, g2m.features = g2m_genes, s.features = s_genes)
first <- head(seurat_phase@meta.data, 6)
scores <- data.frame(cell = rownames(first), s_score = first$S.Score, g2m_score = first$G2M.Score, phase = first$Phase)
print(scores)
save(scores, "scores.csv")
draw("pca_phase.png", DimPlot(seurat_phase, reduction = "pca", group.by = "Phase"))
draw("pca_phase_split.png", DimPlot(seurat_phase, reduction = "pca", group.by = "Phase", split.by = "Phase"), 9)

# Group the cells by their mitochondrial share.
ratio <- seurat_phase$mitoRatio
quartiles <- data.frame(share = c("least", "first quartile", "median", "mean", "third quartile", "most"), value = as.numeric(c(quantile(ratio, c(0, .25, .5)), mean(ratio), quantile(ratio, c(.75, 1)))))
print(quartiles)
save(quartiles, "mito.csv")
seurat_phase$mitoFr <- cut(ratio, breaks = c(-Inf, 0.0144, 0.0199, 0.0267, Inf), labels = c("Low", "Medium", "Medium high", "High"))
groups <- rbind(data.frame(group = c("G1", "G2M", "S"), kind = "phase", cells = as.integer(table(seurat_phase$Phase)[c("G1", "G2M", "S")])),
                data.frame(group = levels(seurat_phase$mitoFr), kind = "mitochondria", cells = as.integer(table(seurat_phase$mitoFr))))
print(groups)
save(groups, "groups.csv")
draw("pca_mito.png", DimPlot(seurat_phase, reduction = "pca", group.by = "mitoFr"))
draw("pca_mito_split.png", DimPlot(seurat_phase, reduction = "pca", group.by = "mitoFr", split.by = "mitoFr"), 9)

# Transform each sample.
options(future.globals.maxSize = 4000 * 1024^2)
split_seurat <- SplitObject(seurat_phase, split.by = "sample")
for (i in seq_along(split_seurat)) {
  split_seurat[[i]] <- SCTransform(split_seurat[[i]], vars.to.regress = "mitoRatio", vst.flavor = "v2", verbose = FALSE)
}
print(split_seurat$ctrl@assays)
print(split_seurat$stim@assays)
ranked <- lapply(split_seurat, VariableFeatures)
sct <- data.frame(rank = 1:10, ctrl = ranked$ctrl[1:10], stim = ranked$stim[1:10])
print(sct)
save(sct, "sct_genes.csv")
cat(length(intersect(ranked$ctrl, ranked$stim)), "of the 3000 most variable genes are the same in both samples\n")
