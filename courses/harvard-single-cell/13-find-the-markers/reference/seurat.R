# Find the genes that mark each group of cells, compare close groups, and name the groups. The course's own code, with the tables written by us.
suppressPackageStartupMessages({ library(Seurat); library(dplyr); library(tibble); library(purrr); library(ggplot2) })
set.seed(1234)
save <- function(table, file) write.csv(table, file, row.names = FALSE)
draw <- function(file, plot, width = 7, height = 5) { png(file, width * 100, height * 100, res = 100, type = "cairo"); print(plot); invisible(dev.off()) }

seurat_integrated <- readRDS("data/seurat_integrated.rds")
draw("groups.png", DimPlot(seurat_integrated, group.by = "integrated_snn_res.0.8", reduction = "umap", label = TRUE, label.size = 6))
DefaultAssay(seurat_integrated) <- "RNA"
seurat_integrated <- NormalizeData(seurat_integrated, verbose = FALSE)
Idents(seurat_integrated) <- "integrated_snn_res.0.8"

# Compare each group with all other cells.
markers <- FindAllMarkers(seurat_integrated, assay = "RNA", layer = "data", only.pos = TRUE, logfc.threshold = 0.25, verbose = FALSE)
cat(nrow(markers), "markers of", length(unique(markers$cluster)), "groups\n")
markers_filtered <- markers %>% filter(!grepl("^(RPL|RPS)", gene))
cat(nrow(markers_filtered), "without the ribosomal genes\n")
best <- markers_filtered %>% group_by(group = cluster) %>% summarise(markers = n(), first = gene[1], second = gene[2], third = gene[3])
print(as.data.frame(best))
save(best, "markers.csv")

# Add what each gene is.
annotations <- read.csv("data/annotation.csv")
described <- unique(annotations[, c("gene_name", "description")])
first <- markers_filtered %>% head() %>% left_join(y = described, by = c("gene" = "gene_name"), multiple = "first")
first <- first[, c("gene", "avg_log2FC", "pct.1", "pct.2", "description")]
colnames(first) <- c("gene", "avg_log2fc", "pct_1", "pct_2", "description")
print(first)
save(first, "described.csv")

# Find markers that hold in both samples.
get_conserved <- function(cluster, ...) {
  FindConservedMarkers(seurat_integrated, ident.1 = cluster, grouping.var = "sample", only.pos = TRUE, verbose = FALSE, ...) %>%
    rownames_to_column(var = "gene") %>%
    cbind(cluster_id = cluster, .)
}
conserved_markers <- map_dfr(c(1, 3, 6, 8), get_conserved) %>% filter(!grepl("^(RPL|RPS)", gene))
top10 <- conserved_markers %>% group_by(cluster_id) %>% slice_head(n = 10)
top <- top10 %>% ungroup() %>% transmute(marker = paste(cluster_id, gene), group = cluster_id, gene, ctrl_log2fc = ctrl_avg_log2FC, stim_log2fc = stim_avg_log2FC, ctrl_pct = ctrl_pct.1, stim_pct = stim_pct.1)
print(as.data.frame(top))
save(top, "conserved.csv")

# Look at the states of the T cells.
markers <- list(
  "CD4+ T cells" = c("CD3D", "IL7R"),
  "Naive T cells" = c("CCR7", "SELL"),
  "Activated T cells" = c("CREM", "CD69"),
  "Heat shock proteins" = c("HSPH1", "HSPE1"),
  "DNA damage repair" = c("DNAJB1"))
draw("t_cells.png", DotPlot(seurat_integrated, markers, assay = "RNA", idents = c("1", "3", "6", "8")) + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)), 9)

# Compare one group with its neighbours.
cd4_tcells <- FindMarkers(seurat_integrated, ident.1 = 3, ident.2 = c(1, 6, 8), verbose = FALSE)
cat(nrow(cd4_tcells), "genes tested between group 3 and groups 1, 6 and 8\n")
between <- cd4_tcells %>% rownames_to_column(var = "gene")
between <- bind_rows(head(between), between %>% subset(gene %in% c("SELL", "CCR7", "CREM"))) %>% distinct(gene, .keep_all = TRUE)
between <- between[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]
colnames(between) <- c("gene", "avg_log2fc", "pct_1", "pct_2", "p_adj")
print(between)
save(between, "between.csv")

# Name the groups.
seurat_integrated <- RenameIdents(seurat_integrated,
  "1" = "Naive CD4+ T cells", "2" = "CD14+ monocytes", "3" = "Activated T cells", "4" = "CD14+ monocytes",
  "5" = "CD8+ T cells", "6" = "Stressed cells / Unknown", "7" = "B cells", "8" = "CD4+ T cells",
  "9" = "NK cells", "10" = "FCGR3A+ monocytes", "11" = "B cells", "12" = "NK cells",
  "13" = "Conventional dendritic cells", "14" = "B cells", "15" = "Megakaryocytes", "16" = "Plasmacytoid dendritic cells")
draw("named.png", DimPlot(seurat_integrated, reduction = "umap", label = TRUE, label.size = 3, repel = TRUE), 9)
seurat_subset_labeled <- subset(seurat_integrated, idents = "Stressed cells / Unknown", invert = TRUE)
draw("without_stressed.png", DimPlot(seurat_subset_labeled, reduction = "umap", label = TRUE, label.size = 3, repel = TRUE), 9)

# Compare the samples.
seurat_subset_labeled$celltype <- Idents(seurat_subset_labeled)
n_cells <- FetchData(seurat_subset_labeled, vars = c("celltype", "sample")) %>% dplyr::count(celltype, sample)
types <- n_cells %>% group_by(celltype) %>% summarise(ctrl = sum(n[sample == "ctrl"]), stim = sum(n[sample == "stim"]))
print(as.data.frame(types))
save(types, "types.csv")
draw("cells_per_type.png", ggplot(n_cells, aes(x = celltype, y = n, fill = sample)) +
  geom_bar(position = position_dodge(), stat = "identity") + theme_classic() +
  geom_text(aes(label = n), vjust = -.2, position = position_dodge(1)), 18)
seurat_b_cells <- subset(seurat_subset_labeled, subset = (celltype == "B cells"))
Idents(seurat_b_cells) <- "sample"
b_markers <- FindMarkers(seurat_b_cells, ident.1 = "ctrl", ident.2 = "stim", only.pos = FALSE, logfc.threshold = 0.25, verbose = FALSE)
cat(nrow(b_markers), "genes tested in the B cells,", sum(b_markers$p_val_adj < 0.05), "with an adjusted p-value below 0.05\n")
b_cells <- head(b_markers, 10) %>% rownames_to_column(var = "gene") %>% select(gene, avg_log2fc = avg_log2FC, pct_ctrl = pct.1, pct_stim = pct.2, p_adj = p_val_adj)
print(b_cells)
save(b_cells, "b_cells.csv")
if (requireNamespace("EnhancedVolcano", quietly = TRUE)) draw("volcano.png", EnhancedVolcano::EnhancedVolcano(b_markers, row.names(b_markers), x = "avg_log2FC", y = "p_val_adj", title = "B Cells", subtitle = "Stim vs. Ctrl"), 10, 8)
