# The cell cycle scored and taken out: Seurat's guide to cell-cycle scoring and regression. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 700, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
strongest <- function(object, dims) do.call(rbind, lapply(dims, function(d) { t <- TopFeatures(object, dim = d, nfeatures = 20, balanced = TRUE)
  data.frame(place = paste(d, 1:10), positive = t$positive, negative = t$negative) }))
by_phase <- function(object) { a <- aggregate(Embeddings(object, "pca")[, 1:2], list(phase = object$Phase), mean); names(a)[-1] <- c("PC1", "PC2"); a }

# Load the cells.
unzip("data/cell_cycle_vignette_files.zip", exdir = "data")
table_of <- list.files("data", "nestorawa_forcellcycle_expressionMatrix.txt", recursive = TRUE, full.names = TRUE)[1]
exp.mat <- read.table(table_of, header = TRUE, as.is = TRUE, row.names = 1)
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
marrow <- CreateSeuratObject(counts = Matrix::Matrix(as.matrix(exp.mat), sparse = TRUE))
marrow <- NormalizeData(marrow, verbose = FALSE)
marrow <- FindVariableFeatures(marrow, selection.method = "vst", verbose = FALSE)
marrow <- ScaleData(marrow, features = rownames(marrow), verbose = FALSE)
cat(nrow(marrow), "genes in", ncol(marrow), "cells\n")

# See where the cell cycle hides.
marrow <- RunPCA(marrow, features = VariableFeatures(marrow), verbose = FALSE)
save(strongest(marrow, 6:10), "components.csv")
draw("cycle-components.png", DimHeatmap(marrow, dims = c(8, 10)))

# Score each cell for its phase.
marrow <- CellCycleScoring(marrow, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
print(table(marrow$Phase))
save(data.frame(cell = colnames(marrow), S.Score = marrow$S.Score, G2M.Score = marrow$G2M.Score, Phase = marrow$Phase), "scores.csv")
draw("ridges.png", RidgePlot(marrow, features = c("PCNA", "TOP2A", "MCM6", "MKI67"), ncol = 2), 900, 800)
marrow <- suppressWarnings(RunPCA(marrow, features = c(s.genes, g2m.genes), verbose = FALSE))
save(by_phase(marrow), "phases_before.csv")
draw("before.png", DimPlot(marrow))

# Take the cycle out.
marrow <- ScaleData(marrow, vars.to.regress = c("S.Score", "G2M.Score"), features = rownames(marrow), verbose = FALSE)
marrow <- RunPCA(marrow, features = VariableFeatures(marrow), verbose = FALSE)
save(strongest(marrow, 6:10), "components_without.csv")
marrow <- suppressWarnings(RunPCA(marrow, features = c(s.genes, g2m.genes), verbose = FALSE))
save(by_phase(marrow), "phases_without.csv")
draw("without.png", DimPlot(marrow))

# Take out only the difference between the phases.
marrow$CC.Difference <- marrow$S.Score - marrow$G2M.Score
marrow <- ScaleData(marrow, vars.to.regress = "CC.Difference", features = rownames(marrow), verbose = FALSE)
marrow <- RunPCA(marrow, features = VariableFeatures(marrow), verbose = FALSE)
save(strongest(marrow, 6:10), "components_difference.csv")
marrow <- suppressWarnings(RunPCA(marrow, features = c(s.genes, g2m.genes), verbose = FALSE))
save(by_phase(marrow), "phases_difference.csv")
draw("difference.png", DimPlot(marrow))
