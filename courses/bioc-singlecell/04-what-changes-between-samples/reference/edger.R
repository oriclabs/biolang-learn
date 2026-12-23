# The course's episode "Multi-sample analyses", with tables of its results.
# WTChimeraData(samples = 5:10, type = "processed") downloads the same files.
suppressPackageStartupMessages({ library(SingleCellExperiment); library(edgeR); library(scater); library(ggplot2); library(scrapper); library(pheatmap) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7, height = 7) { png(file, width = width, height = height, units = "in", res = 100); if (is.function(plot)) plot() else print(plot); invisible(dev.off()) }

# Load six samples.
genes <- updateObject(readRDS("data/genes.rds"))
load <- function(s) {
  cells <- as.list(updateObject(readRDS(sprintf("data/cells-%d.rds", s)))@listData)
  m <- as(readRDS(sprintf("data/counts-%d.rds", s)), "CsparseMatrix")
  dimnames(m) <- list(genes$ENSEMBL, cells$cell)
  SingleCellExperiment(assays = list(counts = m), colData = DataFrame(cells[c("cell", "sample", "tomato", "pool", "celltype.mapped")]))
}
sce <- do.call(cbind, lapply(5:10, load))
drop <- sce$celltype.mapped %in% c("stripped", "Doublet")
sce <- sce[, !drop]
set.seed(29482)
idx <- unlist(tapply(colnames(sce), sce$sample, function(x) {
  perc <- round(0.50 * length(x))
  sample(x, perc)
}))
sce <- sce[, idx]
sce
save(data.frame(cell = colnames(sce), sample = sce$sample, type = sce$celltype.mapped), "cells.csv")

# See the samples lie apart.
sce <- sce |> normalizeRnaCounts.se() |> chooseRnaHvgs.se()
sce <- sce |> runPca.se(features = rowData(sce)$hvg) |> runTsne.se()
sce$sample <- as.factor(sce$sample)
color_vec <- c("#5A5156", "#E4E1E3", "#F6222E", "#FE00FA", "#16FF32", "#3283FE", "#FEAF16", "#B00068", "#1CFFCE", "#90AD1C", "#2ED9FF", "#DEA0FD",
  "#AA0DFE", "#F8A19F", "#325A9B", "#C4451C", "#1C8356", "#85660D", "#B10DA1", "#3B00FB", "#1CBE4F", "#FA0087", "#333333", "#F7E1A0",
  "#C075A6", "#782AB6", "#AAF400", "#BDCDFF", "#822E1C", "#B5EFB5", "#7ED7D1", "#1C7F93", "#D85FF7", "#683B79", "#66B0FF", "#FBE426")
by_type <- function(x) plotTSNE(x, colour_by = "celltype.mapped") + scale_color_manual(values = color_vec) + theme(legend.position = "bottom")
draw("samples_before.png", plotTSNE(sce, colour_by = "sample"))
draw("types_before.png", by_type(sce), 9, 9)

# Bring the samples together.
merged <- correctMnn.se(sce, block = sce$sample)
merged <- runTsne.se(merged, reddim.type = "MNN")
draw("samples_after.png", plotTSNE(merged, colour_by = "sample"))
draw("types_after.png", by_type(merged), 9, 9)
of_own <- function(x) mean(BiocNeighbors::findKNN(x, 15, get.distance = FALSE)$index |> apply(2, function(i) sce$sample[i] == sce$sample))
near <- data.frame(state = c("before", "after"), own_sample = c(of_own(reducedDim(sce, "PCA")), of_own(reducedDim(merged, "MNN"))))
save(print(near), "mixing.csv")

# Add up the cells of each type in each sample.
summed <- aggregateAcrossCells.se(merged, factors = colData(merged)[, c("celltype.mapped", "sample")])
summed
colnames(summed) <- summed$sample

# Test the genes of one cell type.
current <- summed[, summed$celltype.mapped == "Mesenchyme"]
y <- DGEList(assay(current, "sums"), samples = colData(current))
discarded <- current$counts < 10
y <- y[, !discarded]
keep <- filterByExpr(y, group = current$tomato)
y <- y[keep, ]
table(keep)
y <- normLibSizes(y)
save(data.frame(sample = colnames(y), cells = y$samples$counts, total = y$samples$lib.size, factor = y$samples$norm.factors), "mesenchyme_samples.csv")
draw("md.png", function() { par(mfrow = c(2, 3)); for (i in seq_len(ncol(y))) plotMD(y, column = i) }, 10, 7)
draw("mds.png", function() limma::plotMDS(cpm(y, log = TRUE), col = ifelse(y$samples$tomato, "red", "blue")))
design <- model.matrix(~factor(pool) + factor(tomato), data = y$samples)
y <- estimateDisp(y, design)
draw("bcv.png", function() plotBCV(y))
fit <- glmQLFit(y, design, robust = TRUE)
draw("ql.png", function() plotQLDisp(fit))
res <- glmQLFTest(fit, coef = ncol(design))
summary(decideTests(res))
result <- function(res) { t <- topTags(res, n = Inf, sort.by = "PValue")$table; data.frame(row = rownames(t), logFC = t$logFC, p = t$PValue, padj = t$FDR) }
print(head(result(res)))
save(result(res), "mesenchyme.csv")

# Compare two designs.
current <- summed[, summed$celltype.mapped == "Erythroid3"]
y <- DGEList(assay(current, "sums"), samples = colData(current))
y <- y[, !(current$counts < 10)]
y <- normLibSizes(y[filterByExpr(y, group = current$tomato), ])
design <- model.matrix(~factor(pool) + factor(tomato), data = y$samples)
design2 <- model.matrix(~factor(tomato), data = y$samples)
y <- estimateDisp(y, design)
save(result(glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = ncol(design))), "erythroid_pool.csv")
save(result(glmQLFTest(glmQLFit(y, design2, robust = TRUE), coef = ncol(design2))), "erythroid_plain.csv")
for (f in c("erythroid_pool.csv", "erythroid_plain.csv")) cat(f, sum(read.csv(f)$padj < 0.05), "genes change\n")

# Compare the number of cells.
abundances <- unclass(table(merged$celltype.mapped, merged$sample))
abundances <- abundances[rowSums(abundances) >= 10, ]
save(data.frame(type = rownames(abundances), as.data.frame(abundances) |> setNames(paste0("s", colnames(abundances)))), "abundance.csv")
extra.info <- colData(merged)[match(colnames(abundances), merged$sample), ]
y.ab <- DGEList(abundances, samples = extra.info)
design <- model.matrix(~factor(pool) + factor(tomato), y.ab$samples)
y.ab <- estimateDisp(y.ab, design, trend = "none")
fit.ab <- glmQLFit(y.ab, design, robust = TRUE, abundance.trend = FALSE)
y.ab2 <- normLibSizes(y.ab)
y.ab2 <- estimateDisp(y.ab2, design, trend = "none")
fit.ab2 <- glmQLFit(y.ab2, design, robust = TRUE, abundance.trend = FALSE)
res2 <- glmQLFTest(fit.ab2, coef = ncol(design))
print(head(result(res2)))
save(result(res2), "types_normalised.csv")
res.lfc <- glmTreat(fit.ab, coef = ncol(design), lfc = 1)
print(head(result(res.lfc)))
save(result(res.lfc), "types_beyond_two.csv")
anno_df <- y.ab$samples[, c("tomato", "pool")]
anno_df$pool <- as.character(anno_df$pool)
anno_df$tomato <- ifelse(anno_df$tomato, "tomato+", "tomato-")
draw("abundance.png", function() pheatmap(y.ab$counts, annotation_col = anno_df))
