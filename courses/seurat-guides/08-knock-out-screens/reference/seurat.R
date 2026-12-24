# Which cells did a knock-out change? Seurat's guide to Mixscape. The tables are written by us.
suppressPackageStartupMessages({ library(Seurat); library(ggplot2); library(patchwork); library(scales); library(dplyr) })
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 1000, height = 700) { png(file, width, height, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }
custom_theme <- theme(plot.title = element_text(size = 16, hjust = 0.5), legend.key.size = unit(0.7, "cm"), legend.text = element_text(size = 14))
maps <- function(object, reduction) {
  names <- list(xlab("UMAP 1"), ylab("UMAP 2"), custom_theme)
  p1 <- suppressMessages(DimPlot(object, group.by = "replicate", pt.size = 0.2, reduction = reduction, cols = "Dark2") + scale_color_brewer(palette = "Dark2") + ggtitle("Biological Replicate") + names)
  p2 <- DimPlot(object, group.by = "Phase", pt.size = 0.2, reduction = reduction) + ggtitle("Cell Cycle Phase") + names
  p3 <- DimPlot(object, group.by = "crispr", split.by = "crispr", ncol = 1, pt.size = 0.2, reduction = reduction, cols = c("grey39", "goldenrod3")) + ggtitle("Perturbation Status") + names
  (p1 / p2 + plot_layout(guides = "auto")) | p3
}

# Load the cells and their guides.
untar("data/thp1.eccite.SeuratData_3.1.5.tar.gz", files = "thp1.eccite.SeuratData/data/thp1.eccite.rda", exdir = "data")
load("data/thp1.eccite.SeuratData/data/thp1.eccite.rda")
eccite <- suppressWarnings(UpdateSeuratObject(thp1.eccite))
for (assay in c("RNA", "ADT", "HTO", "GDO")) eccite[[assay]] <- as(eccite[[assay]], Class = "Assay5")
eccite <- NormalizeData(eccite, assay = "ADT", normalization.method = "CLR", margin = 2, verbose = FALSE)
print(eccite)
targets <- as.data.frame(table(target = eccite$gene), responseName = "cells")
print(targets)
save(targets, "targets.csv")

# Look at the cells by their genes.
DefaultAssay(eccite) <- "RNA"
eccite <- NormalizeData(eccite, verbose = FALSE) |> FindVariableFeatures(verbose = FALSE) |> ScaleData(verbose = FALSE)
eccite <- RunPCA(eccite, verbose = FALSE)
eccite <- RunUMAP(eccite, dims = 1:40, verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(eccite, "pca")[1:20]), "components.csv")
draw("before.png", maps(eccite, "umap"))

# Compare each cell with its nearest untouched cells.
eccite <- CalcPerturbSig(eccite, assay = "RNA", slot = "data", gd.class = "gene", nt.cell.class = "NT", reduction = "pca", ndims = 40, num.neighbors = 20, split.by = "replicate", new.assay.name = "PRTB")
DefaultAssay(eccite) <- "PRTB"
VariableFeatures(eccite) <- VariableFeatures(eccite[["RNA"]])
eccite <- ScaleData(eccite, do.scale = FALSE, do.center = TRUE, verbose = FALSE)
eccite <- RunPCA(eccite, reduction.key = "prtbpca", reduction.name = "prtbpca", verbose = FALSE)
eccite <- RunUMAP(eccite, dims = 1:40, reduction = "prtbpca", reduction.key = "prtbumap", reduction.name = "prtbumap", verbose = FALSE)
save(data.frame(component = 1:20, stdev = Stdev(eccite, "prtbpca")[1:20]), "signature_components.csv")
draw("after.png", maps(eccite, "prtbumap"))

# Find the cells that a knock-out changed.
eccite <- RunMixscape(eccite, assay = "PRTB", slot = "scale.data", labels = "gene", nt.class.name = "NT", min.de.genes = 5, iter.num = 10, de.assay = "RNA", verbose = FALSE, prtb.type = "KO")
kinds <- as.data.frame.matrix(table(eccite$gene, eccite$mixscape_class.global))
kinds <- data.frame(target = rownames(kinds), KO = kinds$KO, NP = kinds$NP, NT = kinds$NT)
print(kinds)
save(kinds, "kinds.csv")
df <- as.data.frame(prop.table(table(Var1 = eccite$mixscape_class.global, Var2 = eccite$NT), 2), responseName = "value")
df$Var2 <- as.character(df$Var2)
test <- df[df$Var1 == "KO", ]
df$Var1 <- factor(df$Var1, levels = c("NT", "NP", "KO"))
df$gene <- sapply(df$Var2, function(x) strsplit(x, split = "g")[[1]][1])
df$guide_number <- sapply(df$Var2, function(x) strsplit(x, split = "g")[[1]][2])
save(data.frame(guide = test$Var2, share = test$value)[order(test$Var2), ], "guides.csv")
draw("guides.png", ggplot(df[df$gene != "NT", ], aes(x = guide_number, y = value * 100, fill = Var1)) + geom_bar(stat = "identity") + theme_classic() +
  scale_fill_manual(values = c("grey49", "grey79", "coral1")) + ylab("% of cells") + xlab("sgRNA") +
  theme(axis.text.x = element_text(size = 18, hjust = 1), axis.text.y = element_text(size = 18), axis.title = element_text(size = 16), strip.text = element_text(size = 16, face = "bold")) +
  facet_wrap(vars(gene), ncol = 5, scales = "free") + labs(fill = "mixscape class") + theme(legend.title = element_text(size = 14), legend.text = element_text(size = 12)), 1200, 1100)

# Look at one target closely.
draw("scores.png", PlotPerturbScore(eccite, target.gene.ident = "IFNGR2", mixscape.class = "mixscape_class", col = "coral2") + labs(fill = "mixscape class"), 800, 600)
Idents(eccite) <- "mixscape_class"
draw("chance.png", VlnPlot(eccite, "mixscape_class_p_ko", idents = c("NT", "IFNGR2 KO", "IFNGR2 NP")) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5), axis.text = element_text(size = 16), plot.title = element_text(size = 20)) + NoLegend() + ggtitle("mixscape posterior probabilities"), 700, 600)
chance <- data.frame(cell = colnames(eccite), chance = eccite$mixscape_class_p_ko)[eccite$gene == "IFNGR2", ]
save(chance, "chance.csv")
Idents(eccite) <- "gene"
draw("heatmap.png", suppressWarnings(MixscapeHeatmap(eccite, ident.1 = "NT", ident.2 = "IFNGR2", balanced = FALSE, assay = "RNA", max.genes = 20, angle = 0, group.by = "mixscape_class", max.cells.group = 300, size = 6.5)) + NoLegend() + theme(axis.text.y = element_text(size = 16)), 1000, 800)
draw("pd-l1.png", VlnPlot(eccite, features = "adt_PDL1", idents = c("NT", "JAK2", "STAT1", "IFNGR1", "IFNGR2", "IRF1"), group.by = "gene", pt.size = 0.2, sort = TRUE, split.by = "mixscape_class.global", cols = c("coral3", "grey79", "grey39")) +
  ggtitle("PD-L1 protein") + theme(axis.text.x = element_text(angle = 0, hjust = 0.5), plot.title = element_text(size = 20), axis.text = element_text(size = 16)), 1000, 600)
protein <- aggregate(FetchData(eccite, "adt_PDL1")[, 1], list(class = eccite$mixscape_class), mean)
names(protein)[2] <- "PDL1"
save(protein, "protein.csv")

# Set the knock-outs apart on one map.
Idents(eccite) <- "mixscape_class.global"
sub <- subset(eccite, idents = c("KO", "NT"))
sub <- suppressWarnings(MixscapeLDA(sub, assay = "RNA", pc.assay = "PRTB", labels = "gene", nt.label = "NT", npcs = 10, logfc.threshold = 0.25, verbose = FALSE))
sub <- RunUMAP(sub, dims = 1:11, reduction = "lda", reduction.key = "ldaumap", reduction.name = "ldaumap", verbose = FALSE)
Idents(sub) <- "mixscape_class"
sub$mixscape_class <- as.factor(sub$mixscape_class)
col <- setNames(hue_pal()(12), levels(sub$mixscape_class))
col["NT"] <- "grey39"
places <- aggregate(abs(Embeddings(sub, "lda")), list(class = sub$mixscape_class), mean)
save(places, "lda.csv")
draw("lda.png", suppressMessages(DimPlot(sub, reduction = "ldaumap", repel = TRUE, label.size = 5, label = TRUE, cols = col) + NoLegend() + scale_color_manual(values = col, drop = FALSE) + ylab("UMAP 2") + xlab("UMAP 1") + custom_theme), 1000, 700)
