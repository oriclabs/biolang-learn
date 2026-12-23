# The course's episode "Working with large data", with tables of its results.
# TENxBrainData20k(), WTChimeraData() and zellkonverter come with the same files.
suppressPackageStartupMessages({ library(SingleCellExperiment); library(HDF5Array); library(scrapper); library(BiocParallel); library(BiocNeighbors); library(ggplot2); library(zellkonverter) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot) { png(file, width = 7, height = 7, units = "in", res = 100); print(plot); invisible(dev.off()) }

# Look into the file.
m <- HDF5Array("data/brain-counts.h5", "counts")
genes <- readRDS("data/brain-genes.rds")
sce.brain <- SingleCellExperiment(list(counts = m), rowData = genes)
counts(sce.brain)
object.size(counts(sce.brain))
file.size(path(counts(sce.brain)))
tmp <- counts(sce.brain)
tmp <- log2(tmp + 1)
tmp

# Read it piece by piece.
is.mito <- grepl("^mt-", rowData(sce.brain)$Symbol)
qcstats <- computeRnaQcMetrics(counts(sce.brain), subsets = list(mito = is.mito))
save(data.frame(cell = seq_along(qcstats$sum), sum = qcstats$sum, detected = qcstats$detected, mito = qcstats$subsets$mito), "brain.csv")
cat(length(qcstats$sum), "cells,", format(mean(qcstats$sum), nsmall = 1), "counts each\n")

# Use every processor.
# MulticoreParam does not work on Windows.
param <- if (.Platform$OS.type == "windows") SnowParam(workers = 2) else MulticoreParam(workers = 2)
unlist(bplapply(X = c(4, 9, 16, 25), FUN = sqrt, BPPARAM = param))

# Find near neighbours fast.
cells <- as.list(updateObject(readRDS("data/cells-5.rds"))@listData)
names5 <- updateObject(readRDS("data/genes.rds"))
wt <- as(readRDS("data/counts-5.rds"), "CsparseMatrix")
dimnames(wt) <- list(names5$ENSEMBL, cells$cell)
sce <- SingleCellExperiment(list(counts = wt), colData = DataFrame(cell = cells$cell, type = cells$celltype.mapped)) |>
  normalizeRnaCounts.se() |> chooseRnaHvgs.se()
sce <- sce |> runPca.se(features = rowData(sce)$hvg)
pc_mat <- reducedDim(sce, "PCA") |> t()
gr_apx <- buildSnnGraph(pc_mat, BNPARAM = AnnoyParam())
gr_ext <- buildSnnGraph(pc_mat, BNPARAM = KmknnParam())
cl_apx <- clusterGraph(gr_apx)$membership
cl_ext <- clusterGraph(gr_ext)$membership
table(cl_apx, cl_ext)
near <- function(p) { i <- findKNN(t(pc_mat), 10, BNPARAM = p, get.distance = FALSE)$index; paste(row(i), i) }
kept <- mean(near(KmknnParam()) %in% near(AnnoyParam()))
agree <- bluster::pairwiseRand(cl_ext, cl_apx, mode = "index")
save(print(data.frame(what = c("exact", "fast"), clusters = c(length(unique(cl_ext)), length(unique(cl_apx))), neighbours = c(1, kept), agreement = c(1, agree))), "neighbours.csv")

# Find components fast.
hvg_subset <- rowData(sce)$hvg |> which() |> head(500)
input_mat <- logcounts(sce)[hvg_subset, ] |> as.matrix() |> scale(center = TRUE, scale = FALSE)
system.time({ s1 <- svd(t(input_mat)) })
system.time({ i1 <- runPca(input_mat) })
input_mat <- as.matrix(logcounts(sce)[hvg_subset, ])
i1 <- runPca(input_mat, number = 5)
exact <- prcomp(t(input_mat))
turned <- function(x) if (x[1] < 0) -x else x
comp_df <- data.frame(cell = seq_len(ncol(input_mat)), exact = turned(exact$x[, "PC1"]), fast = turned(i1$components[1, ]))
save(comp_df, "component.csv")
comp_df$diff <- comp_df$exact - comp_df$fast
max(abs(comp_df$diff))
draw("component.png", ggplot(comp_df, aes(exact, fast)) + geom_abline(lty = 2, color = "grey") + geom_point())
draw("difference.png", ggplot(comp_df, aes(diff)) + geom_histogram())

# Exchange the data with other programs.
example <- readH5AD("data/krumsiek11.h5ad", reader = "R")
example
tab <- table(example$cell_type)
save(data.frame(cell_type = names(tab), cells = as.vector(tab)), "example.csv")
# The course writes with writeH5AD(), which sets up a Python of its own. anndataR writes the same kind of file in R alone.
assay(sce, "logcounts") <- as(logcounts(sce), "CsparseMatrix")
anndataR::write_h5ad(sce, "sample-5.h5ad", mode = "w")
back <- readH5AD("sample-5.h5ad", reader = "R")
dim(back)
