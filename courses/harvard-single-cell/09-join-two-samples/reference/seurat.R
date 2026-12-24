# Join two samples of blood cells with anchors, and compare the components before and after. The course's own code, with the tables written by us.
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

# Transform each sample.
options(future.globals.maxSize = 8000 * 1024^2)
split_seurat <- SplitObject(filtered_seurat, split.by = "sample")
for (i in seq_along(split_seurat)) {
  split_seurat[[i]] <- SCTransform(split_seurat[[i]], vars.to.regress = "mitoRatio", vst.flavor = "v2", verbose = FALSE)
}

# Find the anchors.
integ_features <- SelectIntegrationFeatures(object.list = split_seurat, nfeatures = 3000)
split_seurat <- PrepSCTIntegration(object.list = split_seurat, anchor.features = integ_features)
integ_anchors <- FindIntegrationAnchors(object.list = split_seurat, normalization.method = "SCT", anchor.features = integ_features, verbose = FALSE)
# Seurat lists each pair twice, once from each side.
pairs <- integ_anchors@anchors$score[integ_anchors@anchors$dataset1 == 1]
cat(length(integ_features), "genes,", length(pairs), "pairs of best buddies\n")
genes <- data.frame(rank = 1:10, gene = integ_features[1:10])
print(genes)
save(genes, "features.csv")
found <- data.frame(what = c("pairs", "mean score", "pairs with the highest score"), value = c(length(pairs), mean(pairs), sum(pairs == 1)))
print(found)
save(found, "anchors.csv")

# Join the samples.
seurat_integrated <- IntegrateData(anchorset = integ_anchors, normalization.method = "SCT", verbose = FALSE)
seurat_integrated[["RNA"]] <- JoinLayers(seurat_integrated[["RNA"]])
seurat_integrated <- RunPCA(object = seurat_integrated, verbose = FALSE)

# Compare before and after.
seurat_phase <- FindVariableFeatures(NormalizeData(filtered_seurat, verbose = FALSE), selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seurat_phase <- RunPCA(ScaleData(seurat_phase, verbose = FALSE), verbose = FALSE)
draw("pca_before.png", PCAPlot(seurat_phase, group.by = "sample"))
draw("pca_after.png", PCAPlot(seurat_integrated, group.by = "sample"))
lyz <- FetchData(seurat_phase, "LYZ")[, 1] > 0
measure <- function(scores, when_seen) {
  centre <- function(s) colMeans(scores[lyz & seurat_phase$sample == s, 1:2])
  apart <- sqrt(sum((centre("ctrl") - centre("stim"))^2))
  data.frame(when_seen = when_seen, apart = apart, sd_1 = sd(scores[, 1]), share = apart / sd(scores[, 1]))
}
compared <- rbind(measure(Embeddings(seurat_phase, "pca"), "before"), measure(Embeddings(seurat_integrated, "pca")[colnames(seurat_phase), ], "after"))
print(compared)
save(compared, "compared.csv")
