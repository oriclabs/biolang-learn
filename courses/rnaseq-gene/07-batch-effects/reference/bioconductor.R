# The rnaseqGene workflow's "Removing hidden batch effects", as its authors wrote it, loading gse
# from data/ rather than from the installed airway package, saving each plot at the workflow's
# size, and writing the tables the other programs write. One change to the numbers: a surrogate
# variable's or factor's sign means nothing, and each is turned so the first sample's value is
# positive, as the other programs turn theirs, so that all draw the same plots.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("magrittr")
  library("sva")
  library("RUVSeq")
})

turned <- function(m) sweep(as.matrix(m), 2, ifelse(as.matrix(m)[1, ] < 0, -1, 1), "*")

drawn <- function(file, draw, width = 5, height = 5) {
  svg(file, width = width, height = height)
  draw()
  invisible(dev.off())
}

# The DESeqDataSet and results of the earlier lessons.
load("data/gse.rda")
gse$cell <- gse$donor
gse$dex <- gse$condition
levels(gse$dex) <- c("untrt", "trt")
gse$dex %<>% relevel("untrt")
dds <- DESeqDataSet(gse, design = ~ cell + dex)
keep <- rowSums(counts(dds) >= 10) >= 4
dds <- dds[keep,]
dds <- DESeq(dds)
res <- results(dds, contrast=c("dex","trt","untrt"))

# Using SVA with DESeq2.
dat  <- counts(dds, normalized = TRUE)
idx  <- rowMeans(dat) > 1
dat  <- dat[idx, ]
mod  <- model.matrix(~ dex, colData(dds))
mod0 <- model.matrix(~   1, colData(dds))
svseq <- svaseq(dat, mod, mod0, n.sv = 2)
svseq$sv <- turned(svseq$sv)
svseq$sv
cat("\nsva genes:", nrow(dat), "\n")

# Plot the surrogate variables over the cell lines.
drawn("sva.svg", function() {
  par(mfrow = c(2, 1), mar = c(3,5,3,1))
  for (i in 1:2) {
    stripchart(svseq$sv[, i] ~ dds$cell, vertical = TRUE, main = paste0("SV", i))
    abline(h = 0)
   }
})

# Add the surrogate variables to the design.
ddssva <- dds
ddssva$SV1 <- svseq$sv[,1]
ddssva$SV2 <- svseq$sv[,2]
design(ddssva) <- ~ SV1 + SV2 + dex

# Using RUV with DESeq2.
set <- newSeqExpressionSet(counts(dds))
idx  <- rowSums(counts(set) > 5) >= 2
set  <- set[idx, ]
set <- betweenLaneNormalization(set, which="upper")
not.sig <- rownames(res)[which(res$pvalue > .1)]
empirical <- rownames(set)[ rownames(set) %in% not.sig ]
set <- RUVg(set, empirical, k=2)
pData(set)[, c("W_1", "W_2")] <- turned(pData(set)[, c("W_1", "W_2")])
pData(set)
cat("ruv genes:", nrow(set), "controls:", length(empirical), "\n")

# Plot the factors over the cell lines.
drawn("ruv.svg", function() {
  par(mfrow = c(2, 1), mar = c(3,5,3,1))
  for (i in 1:2) {
    stripchart(pData(set)[, i] ~ dds$cell, vertical = TRUE, main = paste0("W", i))
    abline(h = 0)
   }
})

# Add the factors to the design.
ddsruv <- dds
ddsruv$W1 <- set$W_1
ddsruv$W2 <- set$W_2
design(ddsruv) <- ~ W1 + W2 + dex

write.csv(data.frame(sample = colnames(dds), cell = dds$cell, dex = dds$dex,
                     sv1 = svseq$sv[, 1], sv2 = svseq$sv[, 2],
                     w1 = set$W_1, w2 = set$W_2),
          "factors.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(dat), weight_gam = svseq$pprob.gam, weight_b = svseq$pprob.b),
          "sva_weights.csv", row.names = FALSE)
