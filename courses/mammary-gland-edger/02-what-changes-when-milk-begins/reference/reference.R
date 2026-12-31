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
# A plot of the difference against the mean, with the genes that change in colour.
md_plot <- function(t, file) {
  t$change <- ifelse(t$FDR >= 0.05, "none", ifelse(t$logFC > 0, "up", "down"))
  draw(ggplot(t, aes(logCPM, logFC, colour = change)) + geom_point(size = 0.4, alpha = 0.5) + scale_colour_manual(values = c(down = "#2a78d6", none = "#333333", up = "#e34948")) + labs(x = "average log2 reads per million", y = "log2 fold change"), file)
}

# How much do two mice of a group differ?
y <- estimateDisp(y, design, robust = TRUE)
print(c(y$common.dispersion, sqrt(y$common.dispersion)))
spread <- data.frame(x = y$AveLogCPM, bcv = sqrt(y$tagwise.dispersion), curve = sqrt(y$trended.dispersion))
draw(ggplot(spread, aes(x, bcv)) + geom_point(size = 0.4, alpha = 0.4) + geom_line(aes(y = curve), colour = "#2a78d6", linewidth = 1) + geom_hline(yintercept = sqrt(y$common.dispersion), colour = "red") + labs(x = "average log2 reads per million", y = "biological coefficient of variation"), "spread.png")

# How sure are we of each gene's scatter?
fit <- glmQLFit(y, design, robust = TRUE)
ranked <- function(test) {
  t <- topTags(test, n = Inf)$table
  data.frame(gene = rownames(t), symbol = symbol_of[rownames(t)], t)
}
print(summary(fit$df.prior))
png("quasi.png", width = 4.8, height = 3.4, units = "in", res = 150)
plotQLDisp(fit)
invisible(dev.off())

# Which genes change?
milk <- c(1, -1, 0, 0, 0, 0)
genes <- ranked(glmQLFTest(fit, contrast = milk))
print(head(genes, 10))
count <- function(t) c(down = sum(t$FDR < 0.05 & t$logFC < 0), up = sum(t$FDR < 0.05 & t$logFC > 0))
print(count(genes))
write.csv(with(genes[1:100, ], data.frame(gene, log2fc = logFC, log2_cpm = logCPM, f = F, pvalue = PValue, padj = FDR)), "genes.csv", row.names = FALSE)
md_plot(genes, "genes.png")

# Which genes change by more than half?
strong <- ranked(glmTreat(fit, contrast = milk, lfc = log2(1.5)))
print(head(strong, 10))
print(count(strong))
write.csv(with(strong[1:100, ], data.frame(gene, log2fc = logFC, log2_cpm = logCPM, pvalue = PValue, padj = FDR)), "strong.csv", row.names = FALSE)
md_plot(strong, "strong.png")
write.csv(data.frame(what = c("any change: lower", "any change: higher", "more than half: lower", "more than half: higher"), genes = c(count(genes), count(strong))), "numbers.csv", row.names = FALSE)

# Why do some digits differ from the workflow?
print(packageVersion("edgeR"))

# Are these the numbers of the workflow?
# The workflow's own R code gave the printed numbers; the BioLang program compares with them.
