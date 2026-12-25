# A reference of genes and proteins names new cells: Seurat's guide to multimodal reference mapping. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 900, height = 600) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
load_data <- function(name, file) { inside <- paste0(name, ".SeuratData/data/", name, ".rda"); untar(file.path("data", file), files = inside, exdir = "data"); space <- new.env(); load(file.path("data", inside), space); object <- suppressWarnings(UpdateSeuratObject(space[[ls(space)[1]]])); object[["RNA"]] <- suppressWarnings(as(object[["RNA"]], Class = "Assay5")); object }

# Load the reference and draw its map.
bm <- load_data("bmcite", "bmcite.SeuratData_0.3.0.tar.gz")
bm <- RunUMAP(bm, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_", return.model = TRUE, verbose = FALSE)
draw("reference.png", DimPlot(bm, group.by = "celltype.l2", reduction = "wnn.umap"))
types <- as.data.frame(table(bm$celltype.l2))
save(data.frame(type = as.character(types$Var1), cells = types$Freq), "reference_types.csv")

# Find the components that carry both genes and proteins.
bm <- ScaleData(bm, assay = "RNA", verbose = FALSE)
bm <- RunSPCA(bm, assay = "RNA", graph = "wsnn", verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(bm, "spca")[1:20]), "components.csv")
bm <- FindNeighbors(bm, reduction = "spca", dims = 1:50, graph.name = "spca.annoy.neighbors", k.param = 50, cache.index = TRUE, return.neighbor = TRUE, l2.norm = TRUE, verbose = FALSE)

# Map the cells of eight donors.
new <- load_data("hcabm40k", "hcabm40k.SeuratData_3.0.0.tar.gz")
donors <- lapply(SplitObject(new, split.by = "orig.ident"), NormalizeData, verbose = FALSE)
pairs <- integer(0)
for (i in seq_along(donors)) {
  anchors <- FindTransferAnchors(reference = bm, query = donors[[i]], k.filter = NA, reference.reduction = "spca", reference.neighbors = "spca.annoy.neighbors", dims = 1:50, verbose = FALSE)
  pairs[i] <- nrow(anchors@anchors)
  donors[[i]] <- MapQuery(anchorset = anchors, query = donors[[i]], reference = bm, refdata = list(celltype = "celltype.l2", predicted_ADT = "ADT"), reference.reduction = "spca", reduction.model = "wnn.umap", verbose = FALSE)
}
save(data.frame(donor = names(donors), cells = sapply(donors, ncol), anchors = pairs, median_score = sapply(donors, function(d) median(d$predicted.celltype.score))), "donors.csv")
p1 <- DimPlot(donors[[1]], reduction = "ref.umap", group.by = "predicted.celltype", label.size = 3)
p2 <- DimPlot(donors[[2]], reduction = "ref.umap", group.by = "predicted.celltype", label.size = 3)
draw("two-donors.png", p1 + p2 + plot_layout(guides = "collect"), 1400)

# Look at all donors together.
all_cells <- merge(donors[[1]], donors[2:length(donors)], merge.dr = "ref.umap")
found <- as.data.frame(table(all_cells$predicted.celltype))
save(data.frame(type = as.character(found$Var1), cells = found$Freq, score = as.numeric(tapply(all_cells$predicted.celltype.score, all_cells$predicted.celltype, mean))), "predicted_types.csv")
draw("all-donors.png", DimPlot(all_cells, reduction = "ref.umap", group.by = "predicted.celltype", label = TRUE, repel = TRUE, label.size = 3) + NoLegend(), 800, 700)
p3 <- FeaturePlot(all_cells, features = c("rna_TRDC", "rna_MPO", "rna_AVP"), reduction = "ref.umap", max.cutoff = 3, ncol = 3)
DefaultAssay(all_cells) <- "prediction.score.celltype"
p4 <- FeaturePlot(all_cells, features = c("CD16 Mono", "HSC", "Prog-RBC"), ncol = 3, cols = c("lightgrey", "darkred"))
DefaultAssay(all_cells) <- "predicted_ADT"
p5 <- FeaturePlot(all_cells, features = c("CD45RA", "CD16", "CD161"), reduction = "ref.umap", min.cutoff = "q10", max.cutoff = "q99", cols = c("lightgrey", "darkgreen"), ncol = 3)
draw("genes.png", p3, 1500, 450)
draw("scores.png", p4, 1500, 450)
draw("proteins.png", p5, 1500, 450)
guess <- GetAssayData(all_cells[["predicted_ADT"]], layer = "data")
kinds <- c("CD16 Mono", "CD8 Naive", "HSC", "MAIT", "Memory B", "NK")
save(do.call(rbind, lapply(kinds, function(k) { own <- all_cells$predicted.celltype == k; data.frame(type = k, CD45RA = mean(guess["CD45RA", own]), CD16 = mean(guess["CD16", own]), CD161 = mean(guess["CD161", own])) })), "proteins.csv")
