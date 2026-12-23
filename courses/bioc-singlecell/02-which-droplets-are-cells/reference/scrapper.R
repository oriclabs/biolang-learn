# The course's episode "Exploratory data analysis and quality control", with tables of its results.
# WTChimeraData(samples = 5, type = "raw") downloads the same files.
suppressPackageStartupMessages({ library(SingleCellExperiment); library(DropletUtils); library(ggplot2); library(scater); library(scrapper); library(scDblFinder) })
save <- function(table, file) write.csv(table, file, row.names = FALSE, quote = FALSE)
draw <- function(file, plot, width = 7, height = 7) { png(file, width = width, height = height, units = "in", res = 100); print(plot); invisible(dev.off()) }

# Read every droplet.
raw <- as(readRDS("data/raw-5.rds"), "CsparseMatrix")
genes <- updateObject(readRDS("data/genes.rds"))
rownames(raw) <- genes$ENSEMBL
(sce <- SingleCellExperiment(assays = list(counts = raw), rowData = genes))

# Rank the droplets.
bcrank <- barcodeRanks(counts(sce))
uniq <- !duplicated(bcrank$rank)
line_df <- data.frame(cutoff = names(metadata(bcrank)), value = unlist(metadata(bcrank)))
draw("knee.png", ggplot(bcrank[uniq, ], aes(rank, total)) + geom_point() +
  geom_hline(data = line_df, aes(color = cutoff, yintercept = value), lty = 2) +
  scale_x_log10() + scale_y_log10() + labs(y = "Total UMI count"))
save(data.frame(what = c("droplets", "knee", "inflection", "median"), value = c(ncol(sce), line_df["knee", "value"], line_df["inflection", "value"], median(bcrank$total))), "curve.csv")

# Ask which droplets differ from the soup.
set.seed(100)
e.out <- emptyDrops(counts(sce))
summary(e.out$FDR <= 0.001)
(sce <- sce[, which(e.out$FDR <= 0.001)])
cat(ncol(sce), "droplets hold a cell\n")

# Measure each cell.
is.mito <- grep("^mt-", rowData(sce)$SYMBOL)
qc_df <- computeRnaQcMetrics(counts(sce), subsets = list(mito = is.mito))
colData(sce) <- cbind(colData(sce), qc_df)
save(data.frame(cell = colnames(sce), sum = qc_df$sum, detected = qc_df$detected, mito = qc_df$subsets$mito), "cells.csv")
table(qc_df$sum < 1e4)
table(qc_df$subsets$mito > .10)
summary(qc_df$detected)
summary(qc_df$subsets$mito)

# Set the limits.
limits <- function(t, mads) data.frame(mads = mads, sum = t$sum, detected = t$detected, mito = t$subsets[["mito"]], kept = sum(filterRnaQcMetrics(t, qc_df)))
thresh <- suggestRnaQcThresholds(qc_df)
thresh_strict <- suggestRnaQcThresholds(qc_df, num.mads = 2.5)
sce$keep <- filterRnaQcMetrics(thresh, qc_df)
save(print(rbind(limits(thresh, 3), limits(thresh_strict, 2.5))), "limits.csv")
sce$mito <- qc_df$subsets$mito
draw("qc_sum.png", plotColData(sce, y = "sum", colour_by = "keep") + labs(title = "Total count"))
draw("qc_detected.png", plotColData(sce, y = "detected", colour_by = "keep") + labs(title = "Detected features"))
draw("qc_mito.png", plotColData(sce, y = "mito", colour_by = "keep") + labs(title = "Mito percent"))
draw("qc_both.png", plotColData(sce, x = "sum", y = "mito", colour_by = "keep"))
(sce <- sce[, sce$keep])

# Make the cells comparable.
lib.sf <- centerSizeFactors(sce$sum)
summary(lib.sf)
draw("size_factors.png", ggplot(data.frame(size_factor = lib.sf), aes(size_factor)) + geom_histogram() + scale_x_log10())
sce <- normalizeRnaCounts.se(sce, size.factors = lib.sf)

# Find the genes that vary.
stats_df <- modelGeneVariances(logcounts(sce))$statistics
draw("variances.png", ggplot(stats_df, aes(means, variances)) + geom_point(pch = 15, size = .4) +
  geom_point(aes(y = fitted), color = "dodgerblue", size = .3) + labs(x = "Mean of log-expression", y = "Variance of log-expression"))
sce <- chooseRnaHvgs.se(sce, top = 1000)
order <- head(order(-rowData(sce)$residuals), 20)
varying <- data.frame(gene = rownames(sce), symbol = rowData(sce)$SYMBOL, mean = stats_df$means, variance = stats_df$variances, fitted = stats_df$fitted, residual = stats_df$residuals)[order, ]
print(head(varying, 6), row.names = FALSE)
save(varying, "varying.csv")

# Reduce to 25 dimensions.
sce <- runPca.se(sce, features = rowData(sce)$hvg)
pca_l <- metadata(sce)$PCA
pct_var_df <- data.frame(PC = 1:25, pct_var = 100 * pca_l$variance.explained / pca_l$total.variance)
save(pct_var_df, "explained.csv")
cat(sprintf("the first 8 hold %.1f%% of the variance\n", sum(pct_var_df$pct_var[1:8])))
draw("explained.png", ggplot(pct_var_df, aes(PC, pct_var)) + geom_point() + geom_segment(aes(xend = PC, yend = 0)) + labs(y = "Variance explained (%)"))
draw("pca_sum.png", plotPCA(sce, colour_by = "sum"))
draw("pca_three.png", plotReducedDim(sce, dimred = "PCA", ncomponents = 3))
draw("pca_hbax.png", plotPCA(sce, colour_by = "ENSMUSG00000055609"))

# Draw a map.
set.seed(100)
sce <- runTsne.se(sce)
draw("tsne.png", plotTSNE(sce))
draw("tsne_sox17.png", plotTSNE(sce, colour_by = "ENSMUSG00000025902") + labs(title = "Sox17"))
set.seed(111)
sce <- runUmap.se(sce)
draw("umap.png", plotUMAP(sce))

# Map the authors' cells the same way.
author <- as(readRDS("data/counts-5.rds"), "CsparseMatrix")
rownames(author) <- genes$ENSEMBL
sce5 <- SingleCellExperiment(assays = list(counts = author)) |> normalizeRnaCounts.se() |> chooseRnaHvgs.se()
sce5 <- sce5 |> runPca.se(features = rowData(sce5)$hvg) |> runUmap.se()
draw("umap_author.png", plotUMAP(sce5))

# Look for doublets.
set.seed(100)
sce <- scDblFinder(sce)
table(sce$scDblFinder.class)
draw("tsne_doublets.png", plotTSNE(sce, colour_by = "scDblFinder.class"))
draw("doublet_score.png", plotColData(sce, "detected", "sum", colour_by = "scDblFinder.score"))
draw("doublet_class.png", plotColData(sce, "detected", "sum", colour_by = "scDblFinder.class"))
median_of <- function(x) tapply(x, sce$scDblFinder.class, median)
save(data.frame(class = names(median_of(sce$sum)), cells = as.vector(table(sce$scDblFinder.class)), sum = as.vector(median_of(sce$sum)), detected = as.vector(median_of(sce$detected))), "doublets.csv")
save(data.frame(cell = colnames(sce), score = sce$scDblFinder.score, class = sce$scDblFinder.class), "doublet_cells.csv")
