# Which genes differ between groups of cells, and between samples: Seurat's guide to differential expression.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 700, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
short <- function(found, n) { found <- head(found, n); data.frame(gene = rownames(found), avg_log2FC = found$avg_log2FC, pct.1 = found$pct.1, pct.2 = found$pct.2, p_val = found$p_val, p_val_adj = found$p_val_adj) }

# Load the cells of two conditions.
untar("data/ifnb.SeuratData_3.1.0.tar.gz", files = "ifnb.SeuratData/data/ifnb.rda", exdir = "data")
load("data/ifnb.SeuratData/data/ifnb.rda")
ifnb <- suppressWarnings(UpdateSeuratObject(ifnb))
ifnb[["RNA"]] <- as(ifnb[["RNA"]], Class = "Assay5")
ifnb <- NormalizeData(ifnb, verbose = FALSE)
print(table(ifnb$stim))

# Compare two types of cells.
Idents(ifnb) <- "seurat_annotations"
found <- FindMarkers(ifnb, ident.1 = "CD16 Mono", ident.2 = "CD14 Mono", verbose = FALSE)
print(short(found, 6))
save(short(found, 6), "two_types.csv")
found <- FindMarkers(ifnb, ident.1 = "CD16 Mono", ident.2 = NULL, only.pos = TRUE, verbose = FALSE)
save(short(found, 6), "one_type.csv")

# Say which donor each cell comes from.
info <- rbind(read.table("data/ye1.ctrl.8.10.sm.best", header = TRUE, stringsAsFactors = FALSE), read.table("data/ye2.stim.8.10.sm.best", header = TRUE, stringsAsFactors = FALSE))
info$BARCODE <- gsub("\\-", "\\.", info$BARCODE)
info <- info[grep("SNG", info$BEST), ]
info <- info[!duplicated(info$BARCODE) & !duplicated(info$BARCODE, fromLast = TRUE), ]
rownames(info) <- info$BARCODE
info <- info[, "BEST", drop = FALSE]
names(info) <- "donor_id"
ifnb <- AddMetaData(ifnb, metadata = info)
ifnb$donor_id[is.na(ifnb$donor_id)] <- "unknown"
ifnb <- subset(ifnb, subset = donor_id != "unknown")
cat(ncol(ifnb), "cells with a known donor\n")
donors <- as.data.frame.matrix(table(ifnb$donor_id, ifnb$stim))
save(data.frame(donor = rownames(donors), CTRL = donors$CTRL, STIM = donors$STIM), "donors.csv")

# Add up the cells of each donor and test the donors.
pseudo <- AggregateExpression(ifnb, assays = "RNA", return.seurat = TRUE, group.by = c("stim", "donor_id", "seurat_annotations"), verbose = FALSE)
cat(ncol(pseudo), "sums\n")
pseudo$celltype.stim <- paste(pseudo$seurat_annotations, pseudo$stim, sep = "_")
Idents(pseudo) <- "celltype.stim"
bulk <- suppressMessages(FindMarkers(pseudo, ident.1 = "CD14 Mono_STIM", ident.2 = "CD14 Mono_CTRL", test.use = "DESeq2", verbose = FALSE))
print(short(bulk, 15))
save(short(bulk, 15), "donors_tested.csv")

# Test the cells instead and compare.
ifnb$celltype.stim <- paste(ifnb$seurat_annotations, ifnb$stim, sep = "_")
Idents(ifnb) <- "celltype.stim"
cells <- FindMarkers(ifnb, ident.1 = "CD14 Mono_STIM", ident.2 = "CD14 Mono_CTRL", verbose = FALSE)
print(short(cells, 10))
save(short(cells, 10), "cells_tested.csv")
both <- merge(data.frame(gene = rownames(cells), p_val.sc = cells$p_val), data.frame(gene = rownames(bulk), p_val.bulk = bulk$p_val), by = "gene")
both <- both[order(both$p_val.bulk), ]
common <- both$gene[which(both$p_val.bulk < 0.05 & both$p_val.sc < 0.05)]
counts <- data.frame(found = c("both", "only cells", "only donors"), genes = c(length(common), sum(both$p_val.bulk > 0.05 & both$p_val.sc < 0.05, na.rm = TRUE), sum(both$p_val.bulk < 0.05 & both$p_val.sc > 0.05, na.rm = TRUE)))
print(counts)
save(counts, "agreement.csv")

# Look at genes on which both agree, and at two on which they don't.
shown <- both[both$gene %in% c(common[1:2], "SRGN", "HLA-DRA"), ]
print(shown)
save(shown, "four_genes.csv")
ifnb$donor_id.stim <- paste0(ifnb$stim, "-", ifnb$donor_id)
mono <- c("CD14 Mono_CTRL", "CD14 Mono_STIM")
draw("agree.png", VlnPlot(ifnb, features = common[1:2], idents = mono, group.by = "stim"))
draw("agree-by-donor.png", VlnPlot(ifnb, features = common[1:2], idents = mono, group.by = "donor_id.stim", ncol = 1), 900, 900)
draw("disagree.png", VlnPlot(ifnb, features = c("SRGN", "HLA-DRA"), idents = mono, group.by = "stim"))
draw("disagree-by-donor.png", VlnPlot(ifnb, features = c("SRGN", "HLA-DRA"), idents = mono, group.by = "donor_id.stim", ncol = 1), 900, 900)
