# RNA cells name ATAC cells: Seurat's guide to integrating scRNA-seq and scATAC-seq. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(Signac); library(EnsDb.Hsapiens.v86); library(ggplot2); library(cowplot); library(patchwork) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1400, height = 600) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
load_data <- function(name) { inside <- paste0("pbmcMultiome.SeuratData/data/", name, ".rda"); untar("data/pbmcMultiome.SeuratData_0.1.4.tar.gz", files = inside, exdir = "data"); space <- new.env(); load(file.path("data", inside), space); space[[ls(space)[1]]] }

# Prepare the genes and the open chromatin, each by itself.
rna <- load_data("pbmc.rna")
atac <- load_data("pbmc.atac")
rna[["RNA"]] <- as(rna[["RNA"]], Class = "Assay5")
rna <- subset(rna, seurat_annotations != "filtered")
atac <- subset(atac, seurat_annotations != "filtered")
rna <- ScaleData(FindVariableFeatures(NormalizeData(rna, verbose = FALSE), verbose = FALSE), verbose = FALSE)
rna <- RunUMAP(RunPCA(rna, verbose = FALSE), dims = 1:30, verbose = FALSE)
atac <- FindTopFeatures(RunTFIDF(atac, verbose = FALSE), min.cutoff = "q0", verbose = FALSE)
atac <- RunSVD(atac, verbose = FALSE)
atac <- RunUMAP(atac, reduction = "lsi", dims = 2:30, reduction.name = "umap.atac", reduction.key = "atacUMAP_", verbose = FALSE)
types <- as.data.frame(table(rna$seurat_annotations))
save(data.frame(type = as.character(types$Var1), cells = types$Freq)[types$Freq > 0, ], "types.csv")
save(data.frame(component = 1:20, genes = Stdev(rna, "pca")[1:20], peaks = Stdev(atac, "lsi")[1:20]), "components.csv")
p1 <- DimPlot(rna, group.by = "seurat_annotations", label = TRUE) + NoLegend() + ggtitle("RNA")
p2 <- DimPlot(atac, group.by = "orig.ident", label = FALSE) + NoLegend() + ggtitle("ATAC")
draw("apart.png", p1 + p2)

# Turn open chromatin into activity of genes.
annotations <- suppressWarnings(GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86, verbose = FALSE))
seqlevels(annotations) <- paste0("chr", seqlevels(annotations))
genome(annotations) <- "hg38"
Annotation(atac) <- annotations
file <- "data/pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz"
known <- GetFragmentData(Fragments(atac[["ATAC"]])[[1]], slot = "cells")
Fragments(atac[["ATAC"]]) <- NULL
Fragments(atac[["ATAC"]]) <- CreateFragmentObject(path = file, cells = known, verbose = FALSE)
activity <- GeneActivity(atac, features = VariableFeatures(rna), verbose = FALSE)
atac[["ACTIVITY"]] <- CreateAssayObject(counts = activity)
DefaultAssay(atac) <- "ACTIVITY"
atac <- ScaleData(NormalizeData(atac, verbose = FALSE), features = rownames(atac), verbose = FALSE)
cat(nrow(activity), "genes with an activity in", ncol(activity), "cells\n")
shown <- c("MS4A1", "CD3D", "LEF1", "NKG7", "TREM1", "LYZ")
shown <- shown[shown %in% rownames(activity)]
save(data.frame(gene = shown, fragments = unname(Matrix::rowSums(activity[shown, ])), cells = unname(Matrix::rowSums(activity[shown, ] > 0))), "activity.csv")

# Name the ATAC cells by the RNA cells.
anchors <- FindTransferAnchors(reference = rna, query = atac, features = VariableFeatures(rna), reference.assay = "RNA", query.assay = "ACTIVITY", reduction = "cca", verbose = FALSE)
predicted <- TransferData(anchorset = anchors, refdata = rna$seurat_annotations, weight.reduction = atac[["lsi"]], dims = 2:30, verbose = FALSE)
atac <- AddMetaData(atac, metadata = predicted)
atac$annotation_correct <- atac$predicted.id == atac$seurat_annotations
cat(nrow(anchors@anchors), "anchors;", sum(atac$annotation_correct), "of", ncol(atac), "cells named as they should be\n")
p1 <- DimPlot(atac, group.by = "predicted.id", label = TRUE, reduction = "umap.atac") + NoLegend() + ggtitle("Predicted annotation")
p2 <- DimPlot(atac, group.by = "seurat_annotations", label = TRUE, reduction = "umap.atac") + NoLegend() + ggtitle("Ground-truth annotation")
draw("named.png", p1 | p2)

# Ask how sure and how right the names are.
counts <- table(as.character(atac$seurat_annotations), atac$predicted.id)
right <- sapply(rownames(counts), function(t) if (t %in% colnames(counts)) counts[t, t] else 0)
save(data.frame(type = rownames(counts), cells = as.integer(rowSums(counts)), right = as.integer(right), share = unname(right / rowSums(counts))), "right.csv")
correct <- sum(atac$annotation_correct); incorrect <- sum(!atac$annotation_correct)
save(data.frame(named = c("right", "wrong"), cells = c(correct, incorrect), median_score = c(median(atac$prediction.score.max[atac$annotation_correct]), median(atac$prediction.score.max[!atac$annotation_correct]))), "scores.csv")
shares <- as.data.frame(counts / rowSums(counts))
p1 <- ggplot(shares, aes(Var1, Var2, fill = Freq)) + geom_tile() + scale_fill_gradient(name = "Fraction of cells", low = "#ffffc8", high = "#7d0025") + xlab("Cell type annotation (RNA)") + ylab("Predicted cell type label (ATAC)") + theme_cowplot() + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
labels <- c(paste0("FALSE (n = ", incorrect, ")"), paste0("TRUE (n = ", correct, ")"))
p2 <- ggplot(FetchData(atac, vars = c("prediction.score.max", "annotation_correct")), aes(prediction.score.max, fill = annotation_correct, colour = annotation_correct)) + geom_density(alpha = 0.5) + theme_cowplot() + scale_fill_discrete(name = "Annotation Correct", labels = labels) + scale_color_discrete(name = "Annotation Correct", labels = labels) + xlab("Prediction Score")
draw("right.png", p1 + p2, 1700, 600)

# Draw both kinds of cells on one map.
genes <- VariableFeatures(rna)
values <- GetAssayData(rna, assay = "RNA", layer = "data")[genes, ]
atac[["RNA"]] <- TransferData(anchorset = anchors, refdata = values, weight.reduction = atac[["lsi"]], dims = 2:30, verbose = FALSE)
both <- merge(x = rna, y = atac)
both <- ScaleData(both, features = genes, do.scale = FALSE, verbose = FALSE)
both <- RunPCA(both, features = genes, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(both, "pca")[1:20]), "together.csv")
both <- RunUMAP(both, dims = 1:30, verbose = FALSE)
draw("together.png", DimPlot(both, group.by = c("orig.ident", "seurat_annotations")))
