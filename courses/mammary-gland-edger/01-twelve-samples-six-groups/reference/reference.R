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

# What was measured?
# The counts from GEO: a row for each gene, with its Entrez number and its length first.
raw <- read.delim("data/GSE60450_Lactation-GenewiseCounts.txt.gz", row.names = "EntrezGeneID")
group <- factor(c("B.virgin", "B.virgin", "B.pregnant", "B.pregnant", "B.lactating", "B.lactating", "L.virgin", "L.virgin", "L.pregnant", "L.pregnant", "L.lactating", "L.lactating"))
names <- substring(colnames(raw)[-1], 1, 7)
print(data.frame(sample = names, group = group))
print(dim(raw))

# What are the genes called?
# Genes with an official symbol, from Bioconductor's annotation of the mouse.
org <- dbConnect(SQLite(), "data/org.Mm.eg.sqlite", flags = SQLITE_RO)
symbols <- dbGetQuery(org, "SELECT g.gene_id AS gene, i.symbol FROM genes g JOIN gene_info i ON g._id = i._id")
symbol_of <- setNames(symbols$symbol, symbols$gene)
all <- as.matrix(raw[!is.na(symbol_of[rownames(raw)]), -1])
colnames(all) <- names
print(nrow(all))

# Which genes have enough reads?
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
keep <- filterByExpr(all, design)
y <- normLibSizes(DGEList(all[keep, ], group = group))
print(table(keep))
average <- data.frame(average = rowMeans(cpm(all, log = TRUE, prior.count = 2)), kept = ifelse(keep, "yes", "no"))
draw(ggplot(average, aes(average, fill = kept)) + geom_histogram(binwidth = 0.5) + labs(x = "average log2 reads per million", y = "genes"), "filter.svg")

# Do a few genes take most of the reads?
samples <- data.frame(sample = names, group = group, all_reads = colSums(raw[, -1]), reads = colSums(y$counts), factor = y$samples$norm.factors)
print(samples)
write.csv(samples, "samples.csv", row.names = FALSE)
share <- function(k) 100 * sum(sort(k, decreasing = TRUE)[1:10]) / sum(k)
shares <- data.frame(sample = names, group = group, percent = apply(y$counts, 2, share))
draw(ggplot(shares, aes(sample, percent, fill = group)) + geom_col() + theme(axis.text.x = element_text(angle = 90)) + labs(y = "percent of reads in ten genes"), "top-genes.svg")
write.csv(shares, "shares.csv", row.names = FALSE)

# Which samples are alike?
p <- plotMDS(y, plot = FALSE)
places <- data.frame(sample = names, group = group, x = p$x, y = p$y)
draw(ggplot(places, aes(x, y, colour = group)) + geom_point(size = 2) + labs(x = "leading log2 fold change, dimension 1", y = "dimension 2"), "map.svg")
write.csv(places, "places.csv", row.names = FALSE)

# Does one sample look odd?
smooth <- cpm(y, log = TRUE, prior.count = 3)
against_others <- function(name, file) {
  own <- smooth[, name]
  rest <- rowMeans(smooth[, colnames(smooth) != name])
  draw(ggplot(data.frame(mean = (own + rest) / 2, difference = own - rest), aes(mean, difference)) + geom_point(size = 0.4, alpha = 0.4) + geom_hline(yintercept = 0, colour = "red", linetype = "dashed") + labs(x = "average log2 reads per million", y = "sample minus the others", title = name), file)
}
against_others("MCL1.DG", "first.png")
against_others("MCL1.LE", "milk.png")

# Are these the numbers of the workflow?
# The workflow's own R code gave the printed numbers; the BioLang program compares with them.
