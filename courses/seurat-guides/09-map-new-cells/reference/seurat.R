# New cells named with the help of old ones: Seurat's guide to mapping. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
options(future.globals.maxSize = 8e9)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1300, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
sizes <- function(object) { t <- as.data.frame.matrix(table(object$seurat_clusters, object$tech)); data.frame(group = rownames(t), celseq2 = t$celseq2, smartseq2 = t$smartseq2) }

# Load the cells of eight studies.
untar("data/panc8.SeuratData_3.0.2.tar.gz", files = "panc8.SeuratData/data/panc8.rda", exdir = "data")
load("data/panc8.SeuratData/data/panc8.rda")
panc8 <- suppressWarnings(UpdateSeuratObject(panc8))
panc8[["RNA"]] <- as(panc8[["RNA"]], Class = "Assay5")
print(panc8)
studies <- as.data.frame(table(tech = panc8$tech), responseName = "cells")
print(studies)
save(studies, "studies.csv")

# Group the cells of two of them.
pancreas.ref <- subset(panc8, tech %in% c("celseq2", "smartseq2"))
pancreas.ref[["RNA"]] <- split(pancreas.ref[["RNA"]], f = pancreas.ref$tech)
pancreas.ref <- NormalizeData(pancreas.ref, verbose = FALSE)
pancreas.ref <- FindVariableFeatures(pancreas.ref, verbose = FALSE)
pancreas.ref <- ScaleData(pancreas.ref, verbose = FALSE)
pancreas.ref <- RunPCA(pancreas.ref, verbose = FALSE)
pancreas.ref <- FindNeighbors(pancreas.ref, dims = 1:30, verbose = FALSE)
pancreas.ref <- FindClusters(pancreas.ref, verbose = FALSE)
pancreas.ref <- RunUMAP(pancreas.ref, dims = 1:30, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(pancreas.ref, "pca")[1:20]), "components.csv")
save(sizes(pancreas.ref), "groups_apart.csv")
draw("apart.png", DimPlot(pancreas.ref, group.by = c("celltype", "tech")))

# Bring the two together as a reference.
pancreas.ref <- IntegrateLayers(object = pancreas.ref, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca", verbose = FALSE)
pancreas.ref <- FindNeighbors(pancreas.ref, reduction = "integrated.cca", dims = 1:30, verbose = FALSE)
pancreas.ref <- FindClusters(pancreas.ref, verbose = FALSE)
pancreas.ref <- RunUMAP(pancreas.ref, reduction = "integrated.cca", dims = 1:30, verbose = FALSE)
save(sizes(pancreas.ref), "groups.csv")
draw("together.png", DimPlot(pancreas.ref, group.by = c("tech", "celltype")))

# Name the cells of two other studies.
pancreas.query <- subset(panc8, tech %in% c("fluidigmc1", "celseq"))
pancreas.query <- NormalizeData(pancreas.query, verbose = FALSE)
pancreas.anchors <- FindTransferAnchors(reference = pancreas.ref, query = pancreas.query, dims = 1:30, reference.reduction = "pca", verbose = FALSE)
predictions <- TransferData(anchorset = pancreas.anchors, refdata = pancreas.ref$celltype, dims = 1:30, verbose = FALSE)
pancreas.query <- AddMetaData(pancreas.query, metadata = predictions)
print(nrow(slot(pancreas.anchors, "anchors")))
save(data.frame(cell = colnames(pancreas.query), name = pancreas.query$predicted.id, score = pancreas.query$prediction.score.max), "names.csv")

# Check the names.
pancreas.query$prediction.match <- pancreas.query$predicted.id == pancreas.query$celltype
print(table(pancreas.query$prediction.match))
counts <- as.data.frame(table(name = pancreas.query$predicted.id), responseName = "cells")
counts$right <- as.vector(tapply(pancreas.query$prediction.match, pancreas.query$predicted.id, sum))
print(counts)
save(counts, "types.csv")
draw("violins.png", VlnPlot(pancreas.query, c("REG1A", "PPY", "SST", "GHRL", "VWF", "SOX10"), group.by = "predicted.id"), 1200, 900)

# Put the new cells on the reference's map.
pancreas.ref <- suppressWarnings(RunUMAP(pancreas.ref, dims = 1:30, reduction = "integrated.cca", return.model = TRUE, verbose = FALSE))
pancreas.query <- suppressWarnings(MapQuery(anchorset = pancreas.anchors, reference = pancreas.ref, query = pancreas.query, refdata = list(celltype = "celltype"), reference.reduction = "pca", reduction.model = "umap", verbose = FALSE))
places <- aggregate(Embeddings(pancreas.query, "ref.pca")[, 1:5], list(name = pancreas.query$predicted.celltype), mean)
names(places)[-1] <- paste0("PC", 1:5)
save(places, "places.csv")
p1 <- DimPlot(pancreas.ref, reduction = "umap", group.by = "celltype", label = TRUE, label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Reference annotations")
p2 <- DimPlot(pancreas.query, reduction = "ref.umap", group.by = "predicted.celltype", label = TRUE, label.size = 3, repel = TRUE) + NoLegend() + ggtitle("Query transferred labels")
draw("mapped.png", p1 + p2, 1000, 500)
