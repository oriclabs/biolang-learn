# The lesson in R, written by us: the packages of the workshop, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressMessages({
  library(limma)
  library(edgeR)
  library(ggplot2)
})
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The counts of featureCounts: a column for the gene, five that describe it, and one for each sample.
raw <- read.table("data/yeast_counts_all_chr.txt", sep = "\t", header = TRUE)
names <- c("WT1", "WT2", "WT3", "MT1", "MT2", "MT3")
group <- c("WT", "WT", "WT", "MT", "MT", "MT")
counts <- setNames(raw[, 7:12], names)
rownames(counts) <- raw$Geneid
# A row for each gene and sample, for the plots.
long <- function(m) data.frame(sample = factor(rep(names, each = nrow(m)), names), group = rep(group, each = nrow(m)), value = as.vector(as.matrix(m)))
quartiles <- function(what, m) data.frame(sample = paste0(what, ": ", names), lower = apply(m, 2, quantile, 0.25), median = apply(m, 2, median), upper = apply(m, 2, quantile, 0.75))

# What if we simply did a t-test?
dge <- calcNormFactors(DGEList(counts = counts))
logs <- cpm(dge, log = TRUE, prior.count = 3)
print(head(logs, 3))
print(t.test(logs[6, ] ~ group))
draw(ggplot(data.frame(group = group, value = logs[6, ]), aes(group, value)) + geom_point() + labs(y = "log2 reads per million"), "gene.svg")

# What does voom look at?
design <- model.matrix(~group)
print(design)
v <- voom(dge, design, span = 0.5, adaptive.span = FALSE, save.plot = TRUE)
draw(ggplot(data.frame(x = v$voom.xy$x, y = v$voom.xy$y), aes(x, y)) + geom_point(size = 0.4, alpha = 0.4) + geom_line(data = data.frame(x = v$voom.line$x, y = v$voom.line$y), colour = "red", linewidth = 1) + labs(x = "average log2(reads + 0.5)", y = "root of the standard deviation"), "trend.svg")

# What does voom change?
draw(ggplot(data.frame(before = logs[, "WT1"], after = v$E[, "WT1"]), aes(before, after)) + geom_point(size = 0.4, alpha = 0.4) + geom_abline(colour = "red") + labs(x = "log2 reads per million, 3 added", y = "voom's values, 0.5 added"), "change.svg")

# Should the samples be made alike?
alike <- voom(dge, design, normalize.method = "quantile", span = 0.5, adaptive.span = FALSE)
draw(ggplot(long(v$E), aes(sample, value)) + geom_boxplot() + labs(y = "voom's values"), "voom.svg")
draw(ggplot(long(alike$E), aes(sample, value)) + geom_boxplot() + labs(y = "after quantile normalisation"), "alike.svg")
write.csv(rbind(quartiles("voom", v$E), quartiles("quantile", alike$E)), "quartiles.csv", row.names = FALSE)

# Which genes differ?
fit <- eBayes(lmFit(v, design))
tt <- topTable(fit, coef = 2, n = Inf, sort.by = "P")
print(head(tt))
write.csv(data.frame(gene = rownames(tt), mean = tt$AveExpr, log2fc = tt$logFC, se = tt$logFC / tt$t, stat = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val)[1:100, ], "genes.csv", row.names = FALSE)

# How large must a difference be?
hits <- function(most, least) sum(tt$adj.P.Val <= most & abs(tt$logFC) > least)
numbers <- data.frame(what = c("adjusted p up to 0.05", "adjusted p up to 0.01", "adjusted p up to 0.05 and more than doubled or halved"), genes = c(hits(0.05, 0), hits(0.01, 0), hits(0.05, 1)))
print(numbers)
write.csv(numbers, "numbers.csv", row.names = FALSE)
tt$found <- ifelse(tt$adj.P.Val <= 0.05 & abs(tt$logFC) > 1, "yes", "no")
draw(ggplot(tt, aes(logFC, -log10(P.Value), colour = found)) + geom_point(size = 0.4, alpha = 0.5) + scale_colour_manual(values = c(no = "#333333", yes = "#e34948")) + labs(x = "log2 fold change, wild type over mutant", y = "-log10(p)"), "volcano.svg")

# What would limma do today?
today <- topTable(eBayes(lmFit(voom(dge, design), design)), coef = 2, n = Inf)
print(sum(today$adj.P.Val <= 0.05))

# Are these the numbers of the workshop?
# The workshop's own R code gave the printed numbers; the BioLang program compares with them.
