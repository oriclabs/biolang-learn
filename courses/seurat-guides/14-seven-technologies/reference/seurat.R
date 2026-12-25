# Bringing seven technologies together: Seurat's guide to integrative analysis. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork) })
options(future.globals.maxSize = 8e9)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1000, height = 500) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
sizes <- function(groups) { t <- as.data.frame(table(groups)); data.frame(group = as.character(t$groups), cells = t$Freq) }

# Load cells measured with seven technologies.
untar("data/pbmcsca.SeuratData_3.0.0.tar.gz", files = "pbmcsca.SeuratData/data/pbmcsca.rda", exdir = "data")
load("data/pbmcsca.SeuratData/data/pbmcsca.rda")
obj <- suppressWarnings(UpdateSeuratObject(pbmcsca))
obj <- subset(obj, nFeature_RNA > 1000)
obj[["RNA"]] <- as(obj[["RNA"]], Class = "Assay5")
print(obj)
save(sizes(obj$Method), "methods.csv")

# Group the cells without bringing the technologies together.
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$Method)
obj <- NormalizeData(obj, verbose = FALSE)
obj <- FindVariableFeatures(obj, verbose = FALSE)
save(data.frame(gene = head(VariableFeatures(obj), 10), rank = 1:10), "variable_genes.csv")
obj <- ScaleData(obj, verbose = FALSE)
obj <- RunPCA(obj, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(obj, "pca")[1:20]), "components.csv")
obj <- FindNeighbors(obj, dims = 1:30, reduction = "pca", verbose = FALSE)
obj <- FindClusters(obj, resolution = 2, cluster.name = "unintegrated_clusters", verbose = FALSE)
obj <- RunUMAP(obj, dims = 1:30, reduction = "pca", reduction.name = "umap.unintegrated", verbose = FALSE)
save(sizes(obj$unintegrated_clusters), "groups_apart.csv")
draw("apart.png", DimPlot(obj, reduction = "umap.unintegrated", group.by = c("Method", "CellType")), 1400)

# Bring the technologies together in three ways.
spread <- list()
note <- function(name, reduction) { e <- Embeddings(obj, reduction)[, 1:30]; spread[[name]] <<- data.frame(way = name, first = sd(e[, 1]), second = sd(e[, 2]), third = sd(e[, 3])) }
timed <- function(name, code) cat(name, system.time(code)[["elapsed"]], "s\n")
timed("cca", obj <- IntegrateLayers(object = obj, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca", verbose = FALSE))
timed("rpca", obj <- IntegrateLayers(object = obj, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "integrated.rpca", verbose = FALSE))
timed("harmony", obj <- IntegrateLayers(object = obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", verbose = FALSE))
note("CCA", "integrated.cca"); note("RPCA", "integrated.rpca"); note("Harmony", "harmony")
save(do.call(rbind, spread), "ways.csv")

# Group the cells again and compare.
found <- list()
for (way in c("cca", "rpca", "harmony")) {
  from <- if (way == "harmony") "harmony" else paste0("integrated.", way)
  obj <- FindNeighbors(obj, reduction = from, dims = 1:30, verbose = FALSE)
  obj <- FindClusters(obj, resolution = 2, cluster.name = paste0(way, "_clusters"), verbose = FALSE)
  obj <- RunUMAP(obj, reduction = from, dims = 1:30, reduction.name = paste0("umap.", way), verbose = FALSE)
  save(sizes(obj[[paste0(way, "_clusters")]][, 1]), paste0("groups_", way, ".csv"))
  draw(paste0(way, ".png"), DimPlot(obj, reduction = paste0("umap.", way), group.by = c("Method", "CellType", paste0(way, "_clusters"))), 1800)
}
saveRDS(list(meta = obj[[]], pca = Embeddings(obj, "pca"), cca = Embeddings(obj, "integrated.cca"), rpca = Embeddings(obj, "integrated.rpca"), harmony = Embeddings(obj, "harmony")), "trace.rds")
violin <- function(by, title) VlnPlot(obj, features = "rna_CD8A", group.by = by) + NoLegend() + ggtitle(title)
draw("violins.png", violin("unintegrated_clusters", "CD8A - Unintegrated Clusters") | violin("cca_clusters", "CD8A - CCA Clusters") | violin("harmony_clusters", "CD8A - Harmony Clusters"), 1600)
draw("three-maps.png", DimPlot(obj, reduction = "umap.unintegrated", group.by = "cca_clusters") | DimPlot(obj, reduction = "umap.rpca", group.by = "cca_clusters") | DimPlot(obj, reduction = "umap.harmony", group.by = "cca_clusters"), 1600)

# Join the layers again.
obj <- JoinLayers(obj)
print(obj)
