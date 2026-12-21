# The RNAseq123 workflow's "Data pre-processing", in its own code (RNAseq123 1.34.0,
# Artistic-2.0): the counts and annotation are built as in "Data packaging", from data/; the
# figures are saved at the workflow's sizes, and the tables the other programs write are written
# at the end. Glimma's interactive MDS page is written as the workflow writes it.
suppressMessages({
  library(limma)
  library(Glimma)
  library(edgeR)
  library(Mus.musculus)
  library(RColorBrewer)
})
options(digits = 3, width = 90)
drawn <- function(file, draw, width = 8, height = 4) {
  svg(file, width = width, height = height)
  draw()
  invisible(dev.off())
}

# Read in the counts and samples.
# As in "Data packaging".
files <- c("GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt",
   "GSM1545538_purep53.txt", "GSM1545539_JMS8-2.txt",
   "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
   "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt",
   "GSM1545545_JMS9-P8c.txt")
for (i in files)
  R.utils::gunzip(file.path("data", paste(i, ".gz", sep = "")), destname = i, overwrite = TRUE, remove = FALSE)
x <- readDGE(files, columns = c(1, 3))
samplenames <- substring(colnames(x), 12, nchar(colnames(x)))
colnames(x) <- samplenames
group <- as.factor(c("LP", "ML", "Basal", "Basal", "ML", "LP",
                     "Basal", "ML", "LP"))
x$samples$group <- group
lane <- as.factor(rep(c("L004", "L006", "L008"), c(3, 4, 2)))
x$samples$lane <- lane
geneid <- rownames(x)
genes <- suppressMessages(select(Mus.musculus, keys = geneid, columns = c("SYMBOL", "TXCHROM"),
                                 keytype = "ENTREZID"))
genes <- genes[!duplicated(genes$ENTREZID), ]
x$genes <- genes

# Transformations from the raw scale.
cpm <- cpm(x)
lcpm <- cpm(x, log = TRUE)
L <- mean(x$samples$lib.size) * 1e-6
M <- median(x$samples$lib.size) * 1e-6
c(L, M)
summary(lcpm)

# Remove genes that are lowly expressed.
table(rowSums(x$counts == 0) == 9)
keep.exprs <- filterByExpr(x, group = group)
x <- x[keep.exprs, , keep.lib.sizes = FALSE]
dim(x)
cat(sprintf("genes kept: %d\n", nrow(x)))
lcpm.cutoff <- log2(10 / M + 2 / L)
nsamples <- ncol(x)
col <- brewer.pal(nsamples, "Paired")
lcpm.raw <- lcpm

# Plot the densities before and after.
drawn("density.svg", function() {
  par(mfrow = c(1, 2))
  lcpm <- lcpm.raw
  plot(density(lcpm[, 1]), col = col[1], lwd = 2, ylim = c(0, 0.26), las = 2, main = "", xlab = "")
  title(main = "A. Raw data", xlab = "Log-cpm")
  abline(v = lcpm.cutoff, lty = 3)
  for (i in 2:nsamples) {
    den <- density(lcpm[, i])
    lines(den$x, den$y, col = col[i], lwd = 2)
  }
  legend("topright", samplenames, text.col = col, bty = "n")
  lcpm <- cpm(x, log = TRUE)
  plot(density(lcpm[, 1]), col = col[1], lwd = 2, ylim = c(0, 0.26), las = 2, main = "", xlab = "")
  title(main = "B. Filtered data", xlab = "Log-cpm")
  abline(v = lcpm.cutoff, lty = 3)
  for (i in 2:nsamples) {
    den <- density(lcpm[, i])
    lines(den$x, den$y, col = col[i], lwd = 2)
  }
  legend("topright", samplenames, text.col = col, bty = "n")
})

# Normalise gene expression distributions.
x <- calcNormFactors(x, method = "TMM")
x$samples$norm.factors
x2 <- x
x2$samples$norm.factors <- 1
x2$counts[, 1] <- ceiling(x2$counts[, 1] * 0.05)
x2$counts[, 2] <- x2$counts[, 2] * 5
lcpm.unnormalised <- cpm(x2, log = TRUE)
x2 <- calcNormFactors(x2)
x2$samples$norm.factors
lcpm.normalised <- cpm(x2, log = TRUE)
drawn("normalisation.svg", function() {
  par(mfrow = c(1, 2))
  boxplot(lcpm.unnormalised, las = 2, col = col, main = "")
  title(main = "A. Example: Unnormalised data", ylab = "Log-cpm")
  boxplot(lcpm.normalised, las = 2, col = col, main = "")
  title(main = "B. Example: Normalised data", ylab = "Log-cpm")
})

# Unsupervised clustering of samples.
lcpm <- cpm(x, log = TRUE)
col.group <- group
levels(col.group) <- brewer.pal(nlevels(col.group), "Set1")
col.group <- as.character(col.group)
col.lane <- lane
levels(col.lane) <- brewer.pal(nlevels(col.lane), "Set2")
col.lane <- as.character(col.lane)
mds <- NULL
drawn("mds.svg", function() {
  par(mfrow = c(1, 2))
  mds <<- plotMDS(lcpm, labels = group, col = col.group)
  title(main = "A. Sample groups")
  plotMDS(lcpm, labels = lane, col = col.lane, dim = c(3, 4))
  title(main = "B. Sequencing lanes")
})

# Explore the MDS plot interactively.
glMDSPlot(lcpm, labels = paste(group, lane, sep = "_"),
          groups = x$samples[, c(2, 5)], launch = FALSE)

# Save the results.
write.csv(data.frame(gene = rownames(x), symbol = x$genes$SYMBOL), "kept.csv", row.names = FALSE, na = "")
write.csv(data.frame(sample = colnames(x), lib_size = x$samples$lib.size,
                     norm_factor = x$samples$norm.factors,
                     example_norm_factor = x2$samples$norm.factors), "samples.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(x), lcpm, check.names = FALSE), "log_cpm.csv", row.names = FALSE)
mds4 <- plotMDS(lcpm, ndim = 4, plot = FALSE)
write.csv(data.frame(sample = colnames(x), dim1 = mds4$eigen.vectors[, 1] * sqrt(mds4$eigen.values[1]),
                     dim2 = mds4$eigen.vectors[, 2] * sqrt(mds4$eigen.values[2]),
                     dim3 = mds4$eigen.vectors[, 3] * sqrt(mds4$eigen.values[3]),
                     dim4 = mds4$eigen.vectors[, 4] * sqrt(mds4$eigen.values[4])), "mds.csv", row.names = FALSE)
write.csv(data.frame(dimension = 1:4, var_explained = mds4$var.explained[1:4]),
          "mds_variance.csv", row.names = FALSE)
