# The lesson in R, written by us: the packages of the workflow, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressMessages({
  library(limma)
  library(edgeR)
  library(ggplot2)
  library(RSQLite)
})
draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 150) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The counts from GEO: a row for each gene, with its Entrez number and its length first.
raw <- read.delim("data/GSE60450_Lactation-GenewiseCounts.txt.gz", row.names = "EntrezGeneID")
group <- factor(c("B.virgin", "B.virgin", "B.pregnant", "B.pregnant", "B.lactating", "B.lactating", "L.virgin", "L.virgin", "L.pregnant", "L.pregnant", "L.lactating", "L.lactating"))
names <- substring(colnames(raw)[-1], 1, 7)
# Genes with an official symbol, from Bioconductor's annotation of the mouse.
org <- dbConnect(SQLite(), "data/org.Mm.eg.sqlite", flags = SQLITE_RO)
symbols <- dbGetQuery(org, "SELECT g.gene_id AS gene, i.symbol FROM genes g JOIN gene_info i ON g._id = i._id")
symbol_of <- setNames(symbols$symbol, symbols$gene)
all <- as.matrix(raw[!is.na(symbol_of[rownames(raw)]), -1])
colnames(all) <- names
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
keep <- filterByExpr(all, design)
y <- normLibSizes(DGEList(all[keep, ], group = group))
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
ranked <- function(test) {
  t <- topTags(test, n = Inf)$table
  data.frame(gene = rownames(t), symbol = symbol_of[rownames(t)], t)
}

# Which genes belong to which process?
sets <- do.call(rbind, lapply(c("bp", "cc", "mf"), function(part) dbGetQuery(org, paste0("SELECT DISTINCT g.gene_id AS gene, a.go_id AS term FROM go_", part, "_all a JOIN genes g ON a._id = g._id"))))
terms <- dbGetQuery(dbConnect(SQLite(), "data/GO.sqlite", flags = SQLITE_RO), "SELECT go_id AS term, term AS name FROM go_term")
print(length(unique(sets$term[sets$gene %in% rownames(y)])))

# Which processes slow down when milk begins?
strong <- ranked(glmTreat(fit, contrast = c(1, -1, 0, 0, 0, 0), lfc = log2(1.5)))
strong <- strong[strong$FDR < 0.05, ]
# limma's test of KEGG pathways, given the terms of the gene ontology in their place.
found <- kegga(list(Up = strong$gene[strong$logFC > 0], Down = strong$gene[strong$logFC < 0]), universe = rownames(y), gene.pathway = sets, pathway.names = terms)
found <- data.frame(term = rownames(found), found)
found$name <- terms$name[match(found$term, terms$term)]
down <- found[order(found$P.Down), ]
up <- found[order(found$P.Up), ]
print(head(down, 10))
print(head(up, 10))
write.csv(with(down[1:40, ], data.frame(term, name, size = N, overlap = Down, p_value = P.Down)), "down.csv", row.names = FALSE)
write.csv(with(up[1:40, ], data.frame(term, name, size = N, overlap = Up, p_value = P.Up)), "up.csv", row.names = FALSE)

# What if no gene is certain on its own?
load("data/mouse_c2_v5p1.rda")
cells <- glmQLFTest(fit, contrast = c(0, 0, 1, 0, 0, -1))$table
signatures <- cameraPR(setNames(sign(cells$logFC) * sqrt(cells$F), rownames(cells)), ids2indices(Mm.c2, rownames(cells)))
print(head(signatures, 12))
write.csv(with(signatures[1:40, ], data.frame(term = rownames(signatures)[1:40], size = NGenes, direction = Direction, p_value = PValue, fdr = FDR)), "signatures.csv", row.names = FALSE)

# Where do the genes of a signature stand?
picture <- function(file, ...) {
  svg(file, width = 5.04, height = 5.04)
  barcodeplot(..., xlab = "log2 fold change", quantiles = c(-1, 1))
  invisible(dev.off())
}
picture("stem-cells.svg", cells$logFC, index = rownames(cells) %in% Mm.c2[["LIM_MAMMARY_STEM_CELL_UP"]], index2 = rownames(cells) %in% Mm.c2[["LIM_MAMMARY_STEM_CELL_DN"]], labels = c("L.virgin", "B.virgin"), main = "LIM_MAMMARY_STEM_CELL")
cytokinesis <- glmQLFTest(fit, contrast = c(-1, 0, 1, 0, 0, 0))$table
picture("cytokinesis.svg", cytokinesis$logFC, index = rownames(cytokinesis) %in% sets$gene[sets$term == "GO:0032465"], labels = c("B.lactating", "B.virgin"), main = "GO:0032465")

# How far are the numbers from those of the workflow?
print(found[c("GO:1903047", "GO:0000070", "GO:0007059"), c("N", "Up", "Down", "P.Down")])
