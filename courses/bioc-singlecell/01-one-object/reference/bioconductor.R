# The course's episode "Introduction to Bioconductor and the SingleCellExperiment class", with the files that
# MouseGastrulationData::WTChimeraData(samples = 5) downloads put together here as that function does.
suppressPackageStartupMessages({ library(SingleCellExperiment); library(scater) })
save <- function(table, file) write.csv(table, file, row.names = FALSE, quote = FALSE)

# Put the parts into one object.
sample_of <- function(n) {
  file <- function(what) readRDS(sprintf("data/%s-%d.rds", what, n))
  genes <- updateObject(readRDS("data/genes.rds")); cells <- updateObject(file("cells"))
  sce <- SingleCellExperiment(assays = list(counts = as(file("counts"), "CsparseMatrix")), rowData = genes, colData = cells,
    reducedDims = as.list(file("reduced")@listData))
  rownames(sce) <- genes$ENSEMBL; colnames(sce) <- cells$cell
  sizeFactors(sce) <- file("size-factors")
  sce
}
(sce <- sample_of(5))

# Look at the counts.
names(assays(sce))
counts(sce)[1:3, 1:3]
first <- counts(sce)[, 1]
top <- head(order(-first, seq_along(first)), 10)
most <- data.frame(gene = rownames(sce)[top], symbol = rowData(sce)$SYMBOL[top], reads = first[top])
print(most, row.names = FALSE)
save(most, "most.csv")
round(100 * mean(counts(sce) != 0), 1)

# Look at what is known of the cells and genes.
colData(sce)[1:3, 1:4]
rowData(sce)[1:3, 1:2]

# Add a column.
sce$my_sum <- colSums(counts(sce))
colData(sce)[1:3, ]
save(data.frame(cell = sce$cell, tomato = tolower(sce$tomato), celltype.mapped = sce$celltype.mapped, size_factor = sizeFactors(sce), my_sum = sce$my_sum), "cells.csv")
stages <- as.data.frame(table(stage.mapped = sce$stage.mapped), responseName = "count")
save(stages, "stages.csv")

# Draw the cells.
reducedDims(sce)
svg("positions.svg", width = 7, height = 7)
plotReducedDim(sce, "pca.corrected.E8.5", colour_by = "stage.mapped")
invisible(dev.off())
place <- reducedDim(sce, "pca.corrected.E8.5"); placed <- !is.na(place[, 1])
save(data.frame(cell = sce$cell, stage = sce$stage.mapped, pc1 = place[, 1], pc2 = place[, 2])[placed, ], "positions.csv")

# Make an object of your own.
mat <- matrix(runif(30), ncol = 5)
my_sce <- SingleCellExperiment(assays = list(logcounts = mat))
my_sce$my_col_info <- runif(5)
my_sce

# Put two samples together.
(combined <- cbind(sample_of(5), sample_of(6)))
reads <- tapply(colSums(counts(combined)), combined$sample, sum)
save(data.frame(sample = names(reads), cells = as.vector(table(combined$sample)), reads = as.vector(reads)), "combined.csv")
