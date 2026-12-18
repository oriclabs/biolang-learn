# The course's own code (episode "Gene set enrichment analysis" of "RNA-seq
# analysis with Bioconductor"), each plot saved as SVG, with the numbers and
# tables the other programs print and write. Run from the lesson's folder,
# with data/ beside it.
# Changed: the course reads a saved SummarizedExperiment; here it is built
# from the same files, as the course's episode 3 builds it. The hallmark gene
# sets come from MSigDB's own mouse file rather than the msigdb package's R
# object, so every program reads the same sets. In the picture of the
# hypergeometric draw the colours alternate rather than being drawn at random. simplifyGO is left out, as
# the course leaves it out (it does not run on the course's build either).
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(gplots)
  library(org.Hs.eg.db)
  library(org.Mm.eg.db)
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
})
save <- function(file, draw_it, width = 7, height = 7) {
  svg(file, width = width, height = height)
  draw_it()
  invisible(dev.off())
}
# The scatter of every tested term has thousands of points: a picture, not shapes.
save_png <- function(file, draw_it, width = 7, height = 7) {
  png(file, width = width, height = height, units = "in", res = 100)
  draw_it()
  invisible(dev.off())
}
out <- function(df, file) write.csv(df, file, row.names = FALSE, quote = TRUE)

# Read the data and find the genes that change.
counts <- read.csv("data/GSE96870_counts_cerebellum.csv", row.names = 1)
coldata <- read.csv("data/GSE96870_coldata_cerebellum.csv", row.names = 1)
rowranges <- read.delim("data/GSE96870_rowranges.tsv", sep = "\t", colClasses = c(ENTREZID = "character"),
                        header = TRUE, quote = "", row.names = 5)
coldata <- coldata[match(colnames(counts), rownames(coldata)), ]
se <- SummarizedExperiment(assays = list(counts = as.matrix(counts)),
                           rowRanges = as(rowranges, "GRanges"), colData = coldata)
# only restrict to mRNA (protein-coding genes)
se <- se[rowData(se)$gbkey == "mRNA"]
dds <- DESeqDataSet(se, design = ~ sex + time)
dds <- DESeq(dds, quiet = TRUE)
resSex <- results(dds, contrast = c("sex", "Male", "Female"))
sexDE <- as.data.frame(subset(resSex, padj < 0.05))
sexDEgenes <- rownames(sexDE)
cat(sprintf("genes %d, changed between the sexes %d\n", nrow(se), length(sexDEgenes)))
cat("first:", head(sexDEgenes), "\n")

# The genes on X and Y.
geneGR <- rowRanges(se)
totalGenes <- rownames(se)
XYGeneSet <- totalGenes[as.vector(seqnames(geneGR)) %in% c("X", "Y")]
cat(sprintf("genes on X and Y %d\n", length(XYGeneSet)))
cat("first:", head(XYGeneSet), "\n")
save("venn.svg", function() {
  plot(venn(list("sexDEgenes" = sexDEgenes, "XY gene set" = XYGeneSet), show.plot = FALSE))
  title(paste0("|universe| = ", length(totalGenes)))
})

# Fisher's exact test.
n    <- nrow(se)
n_01 <- length(XYGeneSet)
n_10 <- length(sexDEgenes)
n_11 <- length(intersect(sexDEgenes, XYGeneSet))
n_12 <- n_10 - n_11
n_21 <- n_01 - n_11
n_20 <- n    - n_10
n_02 <- n    - n_01
n_22 <- n_02 - n_12
print(matrix(c(n_11, n_12, n_10, n_21, n_22, n_20, n_01, n_02, n), nrow = 3, byrow = TRUE))
t <- fisher.test(matrix(c(n_11, n_12, n_21, n_22), nrow = 2, byrow = TRUE), alternative = "greater")
cat(sprintf("Fisher p %.5e, odds ratio %.5e\n", t$p.value, t$estimate))
tt <- fisher.test(matrix(c(13, 1121, 41, 20023), nrow = 2, byrow = TRUE), alternative = "greater")
cat(sprintf("the course's other table: p %.5e\n", tt$p.value))

# The hypergeometric distribution.

x <- c(0.265558584415397, 0.4051800937805, 0.227998431474826, 0.655734561894273, 0.499815452509004,
       0.790203021620919, 0.190727806294193, 0.5948854361745, 0.590348041335212, 0.701371267527627,
       0.399560149854168, 0.370056348543549, 0.551192136120043, 0.34426451986819, 0.367914356902751,
       0.746440192372436, 0.516706707602133, 0.720816344122821, 0.477930142383433, 0.221827088189319,
       0.764184272394126, 0.365277512319787, 0.590576131115629, 0.253447497104546, 0.492006503310369,
       0.207780984770145, 0.374589618485104, 0.638345122517968, 0.539185249374838, 0.324656337459692)
y <- c(0.200414425795013, 0.496746241283421, 0.328395436565916, 0.216244738881687, 0.581476879899202,
       0.323180092526939, 0.177885927574307, 0.392278529795337, 0.355995835642594, 0.339471064137756,
       0.178918945431975, 0.490754607978034, 0.596389652718568, 0.197147326999494, 0.540916212091821,
       0.348683538189199, 0.276844146785695, 0.575957542448111, 0.529144088565831, 0.220449103706845,
       0.434979274758531, 0.206268221524961, 0.501870665347459, 0.390398743539801, 0.531222289671245,
       0.463941228366405, 0.341052043179242, 0.591816574451012, 0.150644257730806, 0.354612789072436)
fills <- rep(c("red", "blue"), length.out = 30)
save("hypergeometric.svg", width = 12, height = 9, function() {
  library(grid)
  grid.newpage()
  pushViewport(viewport())
  grid.lines(c(0.1, 0.1, 0.9, 0.9), c(0.7, 0.1, 0.1, 0.7))
  grid.rect(0.45, 0.25, width = 0.66 - 0.45, height = 0.8 - 0.25, just = c("left", "bottom"),
            gp = gpar(fill = "#EEEEEE", col = NA))
  grid.circle(x, y, 0.02, gp = gpar(fill = fills))
  grid.lines(c(0.45, 0.45, 0.66, 0.66), c(0.8, 0.25, 0.25, 0.8))
  grid.text("In total n genes", x = 0.1, y = 0.9, just = "left", gp = gpar(fontsize = 16))
  grid.text("Pick n_+1 XY genes", x = 0.6, y = 0.9, just = "left", gp = gpar(fontsize = 16))
  grid.lines(c(0.52, 0.59), c(0.8, 0.89))
  grid.circle(0.1, 0.05, 0.02, gp = gpar(fill = "red"))
  grid.text("n_1+ DE genes", 0.13, 0.05, just = "left", gp = gpar(fontsize = 16))
  grid.circle(0.1 + 0.2, 0.05, 0.02, gp = gpar(fill = "blue"))
  grid.text("n_2+ non-DE genes", 0.13 + 0.2, 0.05, just = "left", gp = gpar(fontsize = 16))
})
p_hyper <- 1 - phyper(n_11 - 1, n_10, n_20, n_01)
p_upper <- phyper(n_11 - 1, n_10, n_20, n_01, lower.tail = FALSE)
p_turned <- 1 - phyper(n_11 - 1, n_01, n_02, n_10)
cat(sprintf("hypergeometric p %.5e, upper tail %.5e, turned %.5e\n", p_hyper, p_upper, p_turned))
out(data.frame(name = c("genes", "sex_de", "xy_genes", "both", "fisher_p", "odds_ratio", "other_table_p",
                        "phyper_p", "phyper_upper_p", "phyper_turned_p"),
               value = c(n, n_10, n_01, n_11, t$p.value, unname(t$estimate), tt$p.value, p_hyper, p_upper, p_turned)),
    "numbers.csv")

# Gene sets as a list and as a table.
lt <- list(gene_set_1 = c("gene_1", "gene_2", "gene_3"),
           gene_set_2 = c("gene_1", "gene_3", "gene_4", "gene_5", "gene_6"),
           gene_set_3 = c("gene_4", "gene_7"))
df <- data.frame(gene_set = rep(names(lt), times = sapply(lt, length)), gene = unname(unlist(lt)))
print(df)
print(split(df$gene, df$gene_set))
out(df, "gene_set_table.csv")

# Gene Ontology gene sets.
print(keytypes(org.Hs.eg.db))
BP_Id <- mapIds(org.Hs.eg.db, keys = "BP", keytype = "ONTOLOGY", column = "GO", multiVals = "list")[[1]]
cat(sprintf("BP terms with a gene directly %d\n", length(BP_Id)))
BPGeneSets <- mapIds(org.Hs.eg.db, keys = BP_Id, keytype = "GOALL", column = "ENTREZID", multiVals = "list")
BPGeneSets <- BPGeneSets[sapply(BPGeneSets, length) > 0]
cat(sprintf("BP gene sets %d, %d terms\n", length(BPGeneSets), length(unique(names(BPGeneSets)))))
BPGeneSets <- BPGeneSets[!duplicated(names(BPGeneSets))]
sizes <- sapply(BPGeneSets, function(g) length(unique(g)))
out(data.frame(go_id = names(BPGeneSets), genes = unname(sizes)), "go_bp_human.csv")

# KEGG gene sets.
keggGeneSets <- read.table(url("https://rest.kegg.jp/link/pathway/hsa"), sep = "\t")
keggGeneSets[, 1] <- gsub("hsa:", "", keggGeneSets[, 1])
keggGeneSets[, 2] <- gsub("path:", "", keggGeneSets[, 2])
print(head(keggGeneSets))
keggNames <- read.table(url("https://rest.kegg.jp/list/pathway/hsa"), sep = "\t", quote = "")
print(head(keggNames))
kegg <- aggregate(V1 ~ V2, keggGeneSets, function(g) length(unique(g)))
names(kegg) <- c("pathway", "genes")
kegg$name <- keggNames$V2[match(kegg$pathway, keggNames$V1)]
out(kegg, "kegg_human.csv")

# MSigDB gene sets: the hallmark collection of mouse.
gene_sets <- read.gmt("data/mh.all.v2025.1.Mm.symbols.gmt")
names(gene_sets) <- c("gs_name", "gene_symbol")
print(head(gene_sets))
hallmark <- aggregate(gene_symbol ~ gs_name, gene_sets, length)
names(hallmark) <- c("gs_name", "genes")
cat(sprintf("hallmark sets %d\n", nrow(hallmark)))
out(hallmark, "hallmark_sets.csv")

# The genes that change between day 0 and day 8.
resTime <- DESeq2::results(dds, contrast = c("time", "Day8", "Day0"))
timeDE <- as.data.frame(subset(resTime, padj < 0.05 & abs(log2FoldChange) > log2(1.5)))
timeDEgenes <- rownames(timeDE)
cat(sprintf("changed between day 0 and day 8 %d\n", length(timeDEgenes)))
cat("first:", head(timeDEgenes), "\n")
table_of <- function(res) {
  t <- as.data.frame(res)
  data.frame(ID = t$ID, Description = t$Description, GeneRatio = t$GeneRatio, BgRatio = t$BgRatio,
             pvalue = t$pvalue, p.adjust = t$p.adjust, qvalue = t$qvalue, Count = t$Count)
}

# GO enrichment.
resTimeGO <- enrichGO(gene = timeDEgenes, keyType = "SYMBOL", ont = "BP", OrgDb = org.Mm.eg.db)
cat(sprintf("GO terms below the cut-offs %d\n", nrow(as.data.frame(resTimeGO))))
resTimeGO <- enrichGO(gene = timeDEgenes, keyType = "SYMBOL", ont = "BP", OrgDb = org.Mm.eg.db,
                      pvalueCutoff = 1, qvalueCutoff = 1)
resTimeGOTable <- as.data.frame(resTimeGO)
cat(sprintf("GO terms tested %d, universe %d, genes in it %d\n", nrow(resTimeGOTable),
            length(resTimeGO@universe), length(intersect(resTimeGO@gene, resTimeGO@universe))))
print(head(resTimeGOTable[, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust")]))
out(table_of(resTimeGO), "enrich_go.csv")

# KEGG pathway enrichment.
EntrezIDs <- mapIds(org.Mm.eg.db, keys = timeDEgenes, keytype = "SYMBOL", column = "ENTREZID", multiVals = "first")
EntrezIDs <- EntrezIDs[!is.na(EntrezIDs)]
cat(sprintf("Entrez IDs %d\n", length(EntrezIDs)))
resTimeKEGG <- enrichKEGG(gene = EntrezIDs, organism = "mmu", pvalueCutoff = 1, qvalueCutoff = 1)
resTimeKEGGTable <- as.data.frame(resTimeKEGG)
print(head(resTimeKEGGTable[, c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust")]))
out(table_of(resTimeKEGG), "enrich_kegg.csv")

# MSigDB enrichment.
resTimeHallmark <- enricher(gene = timeDEgenes, TERM2GENE = gene_sets, pvalueCutoff = 1, qvalueCutoff = 1)
resTimeHallmarkTable <- as.data.frame(resTimeHallmark)
print(head(resTimeHallmarkTable[, c("ID", "GeneRatio", "BgRatio", "pvalue", "p.adjust")]))
out(table_of(resTimeHallmark), "enrich_hallmark.csv")

# Your own ORA.
ora <- function(genes, gene_sets, universe = NULL) {
  if (is.null(universe)) universe <- unique(unlist(gene_sets)) else universe <- unique(universe)
  genes <- intersect(genes, universe)
  gene_sets <- lapply(gene_sets, intersect, universe)
  n_11 <- sapply(gene_sets, function(x) length(intersect(genes, x)))
  n_10 <- length(genes)
  n_01 <- sapply(gene_sets, length)
  n <- length(universe)
  p <- 1 - phyper(n_11 - 1, n_10, n - n_10, n_01)
  data.frame(gene_set = names(gene_sets), hits = n_11, n_genes = n_10, gene_set_size = n_01,
             n_total = n, p_value = p, p_adjust = p.adjust(p, "BH"))
}
HallmarkGeneSets <- split(gene_sets$gene_symbol, gene_sets$gs_name)
df1 <- ora(timeDEgenes, HallmarkGeneSets)
df2 <- ora(timeDEgenes, HallmarkGeneSets, rownames(se))
df3 <- ora(timeDEgenes, HallmarkGeneSets, keys(org.Mm.eg.db, keytype = "SYMBOL"))
print(head(df2))
cat(sprintf("universes %d %d %d\n", df1$n_total[1], df2$n_total[1], df3$n_total[1]))
out(data.frame(gene_set = df1$gene_set, hits = df1$hits, gene_set_size = df1$gene_set_size,
               p_hallmark = df1$p_value, padj_hallmark = df1$p_adjust, p_coding = df2$p_value,
               padj_coding = df2$p_adjust, p_all = df3$p_value, padj_all = df3$p_adjust),
    "ora_hallmark.csv")
save("compare_universes.svg", function() {
  plot(df1$p_value, df2$p_value, col = 2, pch = 16, xlim = c(0, 1), ylim = c(0, 1),
       xlab = "all hallmark genes as universe (p-values)", ylab = "p-values", main = "compare universes")
  points(df1$p_value, df3$p_value, col = 4, pch = 16)
  abline(a = 0, b = 1, lty = 2)
  legend("topleft", legend = c("all protein-coding genes as universe", "all genes as universe"),
         pch = 16, col = c(2, 4))
})

# Visualization.
save("go_barplot.svg", function() print(barplot(resTimeGO, showCategory = 20)), width = 8, height = 8)
save("go_dotplot.svg", function() print(dotplot(resTimeGO, showCategory = 20)), width = 8, height = 8)
n_11 <- resTimeGOTable$Count
n_10 <- length(intersect(resTimeGO@gene, resTimeGO@universe))
n_01 <- as.numeric(gsub("/.*$", "", resTimeGOTable$BgRatio))
n <- length(resTimeGO@universe)
resTimeGOTable$DE_Ratio <- n_11 / n_01
resTimeGOTable$GS_size <- n_01
resTimeGOTable$log2_Enrichment <- log((n_11 / n_10) / (n_01 / n))
hyper_mean <- n_01 * n_10 / n
n_02 <- n - n_01
n_20 <- n - n_10
hyper_var <- n_01 * n_10 / n * n_20 * n_02 / n / (n - 1)
resTimeGOTable$zScore <- (n_11 - hyper_mean) / sqrt(hyper_var)
out(resTimeGOTable[, c("ID", "DE_Ratio", "GS_size", "log2_Enrichment", "zScore")], "go_metrics.csv")
save("enrichment_bars.svg", width = 8, height = 6, function() print(
  ggplot(resTimeGOTable[1:10, ], aes(x = log2_Enrichment, y = factor(Description, levels = rev(Description)), fill = DE_Ratio)) +
    geom_bar(stat = "identity") +
    geom_text(aes(x = log2_Enrichment, label = sprintf("%.2e", p.adjust)), hjust = 1, col = "white") +
    ylab("")))
save("z_scores.svg", width = 8, height = 6, function() print(
  ggplot(resTimeGOTable[1:10, ], aes(x = zScore, y = factor(Description, levels = rev(Description)), col = DE_Ratio, size = Count)) +
    geom_point() +
    ylab("")))
save_png("enrichment_padj.png", function() print(
  ggplot(resTimeGOTable, aes(x = log2_Enrichment, y = -log10(p.adjust), color = DE_Ratio, size = GS_size)) +
    geom_point() +
    geom_hline(yintercept = -log10(0.01), lty = 2, col = "#444444") +
    geom_vline(xintercept = 1.5, lty = 2, col = "#444444")))

# Up and down separately.
go_of <- function(genes) {
  res <- enrichGO(gene = genes, keyType = "SYMBOL", ont = "BP", OrgDb = org.Mm.eg.db,
                  universe = rownames(se), pvalueCutoff = 1, qvalueCutoff = 1)
  t <- as.data.frame(res)
  n_11 <- t$Count
  n_10 <- length(intersect(res@gene, res@universe))
  n_01 <- as.numeric(gsub("/.*$", "", t$BgRatio))
  n <- length(res@universe)
  t$log2_Enrichment <- log((n_11 / n_10) / (n_01 / n))
  t
}
timeDEupGenes <- rownames(as.data.frame(subset(resTime, padj < 0.05 & log2FoldChange > log2(1.5))))
timeDEdownGenes <- rownames(as.data.frame(subset(resTime, padj < 0.05 & log2FoldChange < -log2(1.5))))
resTimeGOupTable <- go_of(timeDEupGenes)
resTimeGOdownTable <- go_of(timeDEdownGenes)
cat(sprintf("up %d, down %d; GO terms %d and %d\n", length(timeDEupGenes), length(timeDEdownGenes),
            nrow(resTimeGOupTable), nrow(resTimeGOdownTable)))
columns <- c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count", "log2_Enrichment")
out(resTimeGOupTable[, columns], "go_up.csv")
out(resTimeGOdownTable[, columns], "go_down.csv")
resTimeGOupTable[3, "Description"] <- paste(strwrap(resTimeGOupTable[3, "Description"]), collapse = "\n")
direction <- c(rep("up", 5), rep("down", 5))
save("up_down.svg", width = 10, height = 6, function() print(
  ggplot(rbind(resTimeGOupTable[1:5, ], resTimeGOdownTable[1:5, ]),
         aes(x = log2_Enrichment, y = factor(Description, levels = rev(Description)), fill = direction)) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = c("up" = "red", "down" = "darkgreen")) +
    geom_text(aes(x = log2_Enrichment, label = sprintf("%.2e", p.adjust)), hjust = 1, col = "white") +
    ylab("")))
