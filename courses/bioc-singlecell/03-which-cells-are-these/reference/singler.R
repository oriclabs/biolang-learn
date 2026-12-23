# The course's episode "Cell type annotation", with tables of its results.
# WTChimeraData(samples = 5) and EmbryoAtlasData(samples = 29) download the same files.
suppressPackageStartupMessages({ library(SingleCellExperiment); library(AUCell); library(SingleR); library(bluster); library(scater); library(scrapper); library(pheatmap); library(GSEABase) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7, height = 7) { png(file, width = width, height = height, units = "in", res = 100); if (is.function(plot)) plot() else print(plot); invisible(dev.off()) }
load <- function(counts, cells, genes) {
  cells <- as.list(updateObject(readRDS(cells))@listData)
  m <- as(readRDS(counts), "CsparseMatrix")
  dimnames(m) <- list(genes$ENSEMBL[seq_len(nrow(m))], cells$cell)
  SingleCellExperiment(assays = list(counts = m), rowData = genes[seq_len(nrow(m)), ], colData = DataFrame(cells, check.names = FALSE))
}

# Load the cells.
genes <- updateObject(readRDS("data/genes.rds"))
sce <- load("data/counts-5.rds", "data/cells-5.rds", genes)
set.seed(123)
sce <- sce[, sample(ncol(sce), 1000)]
sce <- sce |> normalizeRnaCounts.se() |> chooseRnaHvgs.se()
sce <- sce |> runPca.se(features = rowData(sce)$hvg)
sce

# Group the cells.
sce <- clusterGraph.se(sce)
table(sce$clusters)
sce <- runUmap.se(sce)
draw("clusters.png", plotReducedDim(sce, "UMAP", color_by = "clusters"))
sce <- clusterGraph.se(sce, num.neighbors = 30, output.name = "clust2")
draw("clusters_30.png", plotReducedDim(sce, "UMAP", color_by = "clust2"))
set.seed(1)
arg_list <- list(objective_function = "modularity", resolution_parameter = .5)
sce$leiden_clust <- clusterRows(reducedDim(sce, "PCA"), NNGraphParam(cluster.fun = "leiden", cluster.args = arg_list))
draw("clusters_leiden.png", plotReducedDim(sce, "UMAP", color_by = "leiden_clust"))
save(data.frame(way = c("louvain_10", "louvain_30", "leiden"), clusters = c(nlevels(sce$clusters), nlevels(sce$clust2), nlevels(sce$leiden_clust))), "ways.csv")
save(data.frame(cell = colnames(sce), cluster = sce$clusters, known = sce$celltype.mapped), "clusters.csv")

# Find the genes that mark a cluster.
rownames(sce) <- rowData(sce)$SYMBOL
markers <- scoreMarkers.se(sce, groups = sce$clusters)
c1_markers <- markers[[1]]
top.markers <- head(rownames(c1_markers[order(-c1_markers$auc.mean), ]))
print(as.data.frame(c1_markers[top.markers, c("mean", "auc.mean")]))
save(data.frame(gene = top.markers, mean = c1_markers[top.markers, "mean"], auc = c1_markers[top.markers, "auc.mean"]), "markers.csv")
draw("expression.png", plotExpression(sce, features = top.markers, x = "clusters", color_by = "clusters"), 10, 10)

# Load a labelled atlas.
ref <- load("data/atlas-counts.rds", "data/atlas-cells.rds", genes)
maps <- as.list(updateObject(readRDS("data/atlas-maps.rds"))@listData)
reducedDims(ref) <- lapply(maps, as.matrix)
set.seed(123)
ref <- ref[, sample(ncol(ref), 2000)]
tab <- sort(table(ref$celltype), decreasing = TRUE)
save(data.frame(celltype = names(tab), cells = as.vector(tab)), "atlas.csv")
draw("atlas.png", plotReducedDim(ref[, !is.na(ref$celltype)], dimred = "umap", color_by = "celltype"), 10, 7)
ref <- normalizeRnaCounts.se(ref)
ref <- ref[, !is.na(ref$celltype)]
ref <- ref[, ref$celltype %in% names(tab)[tab >= 10]]
rownames(ref) <- rowData(ref)$SYMBOL
shared_genes <- intersect(rownames(sce), rownames(ref))
sce <- sce[shared_genes, ]
ref <- ref[shared_genes, ]
dim(ref)

# Name each cell after the most alike cells.
res <- SingleR(test = as.matrix(assay(sce, "logcounts")), ref = as.matrix(assay(ref, "logcounts")), labels = ref$celltype)
save(data.frame(cell = colnames(sce), label = res$labels, sure = res$pruned.labels, margin = res$delta.next), "labels.csv")
save(data.frame(cell = colnames(sce), res$scores, check.names = FALSE), "scores.csv")
draw("scores.png", plotScoreHeatmap(res, silent = TRUE)$gtable |> (\(g) function() grid::grid.draw(g))(), 10, 10)
heat <- function(tab, file) draw(file, function() pheatmap(log1p(tab), color = hcl.colors(100)), 10, 10)
heat(table(anno = res$pruned.labels, cluster = sce$clusters), "labels_clusters.png")
heat(table(res$pruned.labels, sce$celltype.mapped), "labels_known.png")
cat(sum(res$labels == sce$celltype.mapped), "of 1000 cells have the label of the authors\n")

# Name each cell by sets of genes.
mrkrs <- scoreMarkers.se(ref, groups = ref$celltype)
print(as.data.frame(mrkrs[["Erythroid3"]][1:6, c("mean", "auc.mean")]))
get_top_n <- function(mrk_df, ntop = 100) rownames(mrk_df[head(order(mrk_df$auc.median, decreasing = TRUE), ntop), ])
sets <- lapply(mrkrs, get_top_n)
save(do.call(rbind, lapply(names(sets), function(x) data.frame(row = paste(x, sets[[x]]), auc = mrkrs[[x]][sets[[x]], "auc.median"]))), "sets.csv")
all.sets <- GeneSetCollection(lapply(names(sets), function(x) GeneSet(unique(sets[[x]]), setName = x)))
set.seed(1)
rankings <- AUCell_buildRankings(as.matrix(counts(sce)), plotStats = FALSE, verbose = FALSE)
cell.aucs <- AUCell_calcAUC(all.sets, rankings)
results <- t(assay(cell.aucs))
save(data.frame(cell = colnames(sce), results, check.names = FALSE), "auc.csv")
new.labels <- colnames(results)[max.col(results)]
save(data.frame(cell = colnames(sce), label = new.labels), "set_labels.csv")
cat(sum(new.labels == sce$celltype.mapped), "of 1000 cells have the label of the authors\n")
nine <- function(which) function() { par(mfrow = c(3, 3)); invisible(AUCell_exploreThresholds(cell.aucs[which], plotHist = TRUE, assign = TRUE)) }
draw("auc.png", nine(1:9), 10, 10)
draw("auc_next.png", nine(10:18), 10, 10)
x <- sets[["Erythroid2"]]; y <- sets[["Erythroid3"]]
cat("Erythroid2 and Erythroid3 share", length(intersect(x, y)), "of 100 genes\n")
