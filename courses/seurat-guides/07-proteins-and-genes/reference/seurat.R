# Proteins and genes of the same cells, as Seurat's guide to multimodal data does it. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1000, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

# Load the counts of genes and proteins.
rna <- as.sparse(read.csv("data/GSE100866_CBMC_8K_13AB_10X-RNA_umi.csv.gz", header = TRUE, row.names = 1))
rna <- CollapseSpeciesExpressionMatrix(rna)
adt <- as.sparse(read.csv("data/GSE100866_CBMC_8K_13AB_10X-ADT_umi.csv.gz", header = TRUE, row.names = 1))
stopifnot(all.equal(colnames(rna), colnames(adt)))
cbmc <- suppressWarnings(CreateSeuratObject(counts = rna))
cbmc[["ADT"]] <- CreateAssay5Object(counts = adt)
print(cbmc)

# Group the cells by their genes.
cbmc <- NormalizeData(cbmc, verbose = FALSE)
cbmc <- FindVariableFeatures(cbmc, verbose = FALSE)
cbmc <- ScaleData(cbmc, verbose = FALSE)
cbmc <- RunPCA(cbmc, verbose = FALSE)
cbmc <- FindNeighbors(cbmc, dims = 1:30, verbose = FALSE)
cbmc <- FindClusters(cbmc, resolution = 0.8, verbose = FALSE)
cbmc <- RunUMAP(cbmc, dims = 1:30, verbose = FALSE)
groups <- data.frame(group = levels(cbmc), cells = as.vector(table(Idents(cbmc))))
print(groups)
save(groups, "groups.csv")
draw("groups.png", DimPlot(cbmc, label = TRUE), 800, 600)

# Compare a protein with its gene.
cbmc <- NormalizeData(cbmc, normalization.method = "CLR", margin = 2, assay = "ADT", verbose = FALSE)
protein <- FeaturePlot(cbmc, "adt_CD19", cols = c("lightgrey", "darkgreen")) + ggtitle("CD19 protein")
gene <- FeaturePlot(cbmc, "rna_CD19") + ggtitle("CD19 RNA")
draw("cd19.png", protein | gene)
levels <- FetchData(cbmc, c("adt_CD19", "adt_CD3", "adt_CD4", "adt_CD8", "adt_CD14", "adt_CD16", "adt_CD56"))
means <- aggregate(levels, list(group = Idents(cbmc)), mean)
names(means) <- c("group", "CD19", "CD3", "CD4", "CD8", "CD14", "CD16", "CD56")
print(means)
save(means, "proteins_by_group.csv")
seen <- data.frame(what = c("cells with CD19 RNA", "B cells", "B cells with CD19 RNA"), cells = c(sum(FetchData(cbmc, "rna_CD19") > 0), sum(Idents(cbmc) == 6), sum(FetchData(cbmc, "rna_CD19")[Idents(cbmc) == 6, ] > 0)))
print(seen)
save(seen, "cd19.csv")

# Find markers of a group among proteins and genes.
draw("cd19-by-group.png", VlnPlot(cbmc, "adt_CD19"), 900, 500)
adt_markers <- FindMarkers(cbmc, ident.1 = 6, assay = "ADT", verbose = FALSE)
rna_markers <- FindMarkers(cbmc, ident.1 = 6, assay = "RNA", verbose = FALSE)
top <- function(m) data.frame(gene = rownames(m), avg_log2FC = m$avg_log2FC, pct.1 = m$pct.1, pct.2 = m$pct.2, p_val = m$p_val, p_val_adj = m$p_val_adj)[1:6, ]
print(top(adt_markers))
print(top(rna_markers))
save(top(adt_markers), "protein_markers.csv")
save(top(rna_markers), "gene_markers.csv")

# Plot proteins against each other.
draw("pairs.png", FeatureScatter(cbmc, "adt_CD19", "adt_CD3") + FeatureScatter(cbmc, "adt_CD3", "rna_CD3E") + FeatureScatter(cbmc, "adt_CD4", "adt_CD8") + FeatureScatter(cbmc, "adt_CD4", "adt_CD8", slot = "counts"), 1300, 900)

# Do the same with a file from 10x.
untar("data/pbmc_10k_protein_v3_filtered_feature_bc_matrix.tar.gz", exdir = "data")
data <- suppressMessages(Read10X("data/filtered_feature_bc_matrix"))
rownames(data[["Antibody Capture"]]) <- gsub("_[control_]*TotalSeqB", "", rownames(data[["Antibody Capture"]]))
pbmc <- suppressWarnings(CreateSeuratObject(counts = data[["Gene Expression"]], min.cells = 3, min.features = 200))
pbmc <- NormalizeData(pbmc, verbose = FALSE)
pbmc[["ADT"]] <- CreateAssay5Object(data[["Antibody Capture"]][, colnames(pbmc)])
pbmc <- NormalizeData(pbmc, assay = "ADT", normalization.method = "CLR", verbose = FALSE)
print(pbmc)
draw("pbmc.png", (FeatureScatter(pbmc, "adt_CD19", "adt_CD3", pt.size = 1) + FeatureScatter(pbmc, "adt_CD4", "adt_CD8a", pt.size = 1) + FeatureScatter(pbmc, "adt_CD3", "CD3E", pt.size = 1)) & NoLegend(), 1200, 450)
v <- FetchData(pbmc, c("adt_CD19", "adt_CD3", "adt_CD4", "adt_CD8a", "CD3E"))
pairs <- data.frame(pair = c("CD19 and CD3", "CD4 and CD8a", "CD3 and its gene CD3E"), correlation = c(cor(v[, 1], v[, 2]), cor(v[, 3], v[, 4]), cor(v[, 2], v[, 5])))
print(pairs)
save(pairs, "correlations.csv")
