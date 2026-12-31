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

# What do the strongest genes do elsewhere?
strong <- ranked(glmTreat(fit, contrast = c(1, -1, 0, 0, 0, 0), lfc = log2(1.5)))
lcpm <- cpm(y, log = TRUE, prior.count = 2)
best <- lcpm[rownames(lcpm) %in% strong$gene[1:30], ]
rownames(best) <- symbol_of[rownames(best)]
colnames(best) <- paste(group, 1:2, sep = "-")
png("heat.png", width = 6.2, height = 6.4, units = "in", res = 150)
coolmap(best, margins = c(7, 7), lhei = c(1, 6), lwid = c(1, 3))
invisible(dev.off())
write.csv(data.frame(gene = rownames(best), best, check.names = FALSE), "heat.csv", row.names = FALSE)

# Does a gene change anywhere among three groups?
three <- makeContrasts(L.pregnant - L.lactating, L.virgin - L.lactating, L.virgin - L.pregnant, levels = design)
changing <- ranked(suppressWarnings(glmQLFTest(fit, contrast = three)))
print(head(changing, 10))
print(sum(changing$FDR < 0.05))
write.csv(with(changing[1:100, ], data.frame(gene, log2fc_1 = changing[1:100, 3], log2fc_2 = changing[1:100, 4], log2fc_3 = changing[1:100, 5], log2_cpm = logCPM, f = F, pvalue = PValue, padj = FDR)), "anywhere.csv", row.names = FALSE)

# Do both cell types change in the same way?
differently <- ranked(glmQLFTest(fit, contrast = c(-1, 1, 0, 1, -1, 0)))
print(head(differently, 10))
print(sum(differently$FDR < 0.05))
write.csv(with(differently[1:100, ], data.frame(gene, log2fc = logFC, log2_cpm = logCPM, f = F, pvalue = PValue, padj = FDR)), "differently.csv", row.names = FALSE)
one <- data.frame(status = factor(sub(".*[.]", "", group), c("virgin", "pregnant", "lactating")), cells = ifelse(startsWith(as.character(group), "B"), "basal", "luminal"), value = lcpm[differently$gene[1], ])
draw(ggplot(one, aes(status, value, colour = cells)) + geom_point(size = 2) + labs(y = paste0(differently$symbol[1], ", log2 reads per million")), "one.svg")
write.csv(data.frame(what = c("change among the three luminal groups", "change differently in the two cell types"), genes = c(sum(changing$FDR < 0.05), sum(differently$FDR < 0.05))), "numbers.csv", row.names = FALSE)

# Why do some digits differ from the workflow?
print(packageVersion("edgeR"))

# Are these the numbers of the workflow?
# The workflow's own R code gave the printed numbers; the BioLang program compares with them.
