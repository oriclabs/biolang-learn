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

# How do the counts come in?
print(dim(counts))
print(head(counts))

# How unequal are the counts?
draw(ggplot(long(counts), aes(sample, value)) + geom_boxplot() + labs(y = "reads"), "counts.svg")
zeros <- colSums(counts == 0)
print(zeros)

# What do logarithms change?
logs <- log2(as.matrix(counts) + 0.5)
draw(ggplot(long(logs), aes(sample, value)) + geom_boxplot() + labs(y = "log2(reads + 0.5)"), "logs.svg")
draw(ggplot(long(logs), aes(value, colour = group, group = sample)) + geom_density() + labs(x = "log2(reads + 0.5)"), "densities.svg")
write.csv(quartiles("log", logs), "quartiles.csv", row.names = FALSE)

# Were all samples read equally often?
samples <- data.frame(sample = factor(names, names), group = group, reads = colSums(counts), zeros = zeros)
print(samples)
draw(ggplot(samples, aes(sample, reads)) + geom_col(), "sizes.svg")
write.csv(samples, "samples.csv", row.names = FALSE)

# How long is the gene?
dge <- calcNormFactors(DGEList(counts = counts))
values <- rpkm(dge, gene.length = raw$Length)
print(head(values))
write.csv(data.frame(sample = names, factor = dge$samples$norm.factors), "factors.csv", row.names = FALSE)
write.csv(data.frame(gene = raw$Geneid, length = raw$Length, values)[1:6, ], "rpkm.csv", row.names = FALSE)

# Are these the numbers of the workshop?
# The workshop's own R code gave the printed numbers; the BioLang program compares with them.
