# The rnaseqGene workflow's "Exploratory analysis and visualization", as its authors wrote it,
# loading gse from data/ rather than from the installed airway package, each plot saved at the
# workflow's size, and writing the tables the other programs write.
# Changed: the simulated counts are drawn after set.seed(1), so the plot repeats. glmpca()
# starts from random values and, with its default optimizer, stops at a different place each
# run; it is also run with Fisher scoring, no penalty and a tight tolerance until it converges,
# and its factors are turned onto their principal axes, so that every program can be compared.
# The principal components and the MDS axes are turned as prcomp and cmdscale give them here:
# SRR1039508 on the side where R puts it.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("magrittr")
  library("vsn")
  library("dplyr")
  library("ggplot2")
  library("hexbin")
  library("pheatmap")
  library("RColorBrewer")
  library("PoiClaClu")
  library("glmpca")
})
save <- function(plot, file, width, height) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# The DESeqDataSet of the last lesson.
load("data/gse.rda")
gse$cell <- gse$donor
gse$dex <- gse$condition
levels(gse$dex) <- c("untrt", "trt")
gse$dex %<>% relevel("untrt")
dds <- DESeqDataSet(gse, design = ~ cell + dex)

# Pre-filter the dataset.
cat(sprintf("genes before: %d\n", nrow(dds)))
smallestGroupSize <- 4
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
dds <- dds[keep,]
cat(sprintf("genes kept: %d\n", nrow(dds)))

# See how the spread of counts grows with their mean.
set.seed(1)
lambda <- 10^seq(from = -1, to = 2, length = 1000)
cts <- matrix(rpois(1000*100, lambda), ncol = 100)
save(meanSdPlot(cts, ranks = FALSE, plot = FALSE)$gg, "mean_sd_poisson.svg", 6, 4.5)
log.cts.one <- log2(cts + 1)
save(meanSdPlot(log.cts.one, ranks = FALSE, plot = FALSE)$gg, "mean_sd_log.svg", 6, 4.5)

# Transform the counts.
vsd <- vst(dds, blind = FALSE)
head(assay(vsd), 3)
rld <- rlog(dds, blind = FALSE)
head(assay(rld), 3)
write.csv(data.frame(gene = rownames(vsd), assay(vsd), check.names = FALSE), "vst.csv", row.names = FALSE)
write.csv(data.frame(gene = rownames(rld), assay(rld), check.names = FALSE), "rlog.csv", row.names = FALSE)

# Compare two samples after each transformation.
dds <- estimateSizeFactors(dds)
df <- bind_rows(
  as_data_frame(log2(counts(dds, normalized=TRUE)[, 1:2]+1)) %>%
         mutate(transformation = "log2(x + 1)"),
  as_data_frame(assay(vsd)[, 1:2]) %>% mutate(transformation = "vst"),
  as_data_frame(assay(rld)[, 1:2]) %>% mutate(transformation = "rlog"))
colnames(df)[1:2] <- c("x", "y")
lvls <- c("log2(x + 1)", "vst", "rlog")
df$transformation <- factor(df$transformation, levels=lvls)
save(ggplot(df, aes(x = x, y = y)) + geom_hex(bins = 80) +
  coord_fixed() + facet_grid( . ~ transformation), "transform.svg", 6, 2.5)

# Measure the distances between samples.
sampleDists <- dist(t(assay(vsd)))
sampleDists
sampleDistMatrix <- as.matrix( sampleDists )
rownames(sampleDistMatrix) <- paste( vsd$dex, vsd$cell, sep = " - " )
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
svg("distances.svg", width = 6.1, height = 4.5)
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colors)
invisible(dev.off())
d <- as.matrix(sampleDists)
write.csv(data.frame(sample = rownames(d), d, check.names = FALSE), "distances.csv", row.names = FALSE)

# Measure the Poisson distances.
poisd <- PoissonDistance(t(counts(dds)))
cat(sprintf("Poisson distances on counts to the power %.4f\n", poisd$alpha))
samplePoisDistMatrix <- as.matrix( poisd$dd )
rownames(samplePoisDistMatrix) <- paste( dds$dex, dds$cell, sep=" - " )
colnames(samplePoisDistMatrix) <- NULL
svg("poisson_distances.svg", width = 6.1, height = 4.5)
pheatmap(samplePoisDistMatrix,
         clustering_distance_rows = poisd$dd,
         clustering_distance_cols = poisd$dd,
         col = colors)
invisible(dev.off())
p <- as.matrix(poisd$dd)
write.csv(data.frame(sample = colnames(dds), `colnames<-`(p, colnames(dds)), check.names = FALSE),
          "poisson_distances.csv", row.names = FALSE)

# Draw the PCA plot.
save(plotPCA(vsd, intgroup = c("dex", "cell")), "pca_groups.svg", 6, 4.5)
pcaData <- plotPCA(vsd, intgroup = c( "dex", "cell"), returnData = TRUE)
pcaData
percentVar <- round(100 * attr(pcaData, "percentVar"))
cat(sprintf("PC1 %.1f%% PC2 %.1f%% of the variance\n", 100 * attr(pcaData, "percentVar")[1],
            100 * attr(pcaData, "percentVar")[2]))
save(ggplot(pcaData, aes(x = PC1, y = PC2, color = dex, shape = cell)) +
  geom_point(size =3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed() +
  ggtitle("PCA with VST data"), "pca.svg", 6, 4.5)

# Draw the generalized PCA plot.
set.seed(1)
gpca <- glmpca(counts(dds), L=2)
# To convergence, then on its principal axes, each turned so its loadings sum to more than 0.
gpca <- glmpca(counts(dds), L = 2, optimizer = "fisher",
               ctl = list(penalty = 0, tol = 1e-12, maxIter = 3000))
cat(sprintf("GLM-PCA deviance %.1f\n", tail(gpca$dev, 1)))
fit <- svd(as.matrix(gpca$factors) %*% t(as.matrix(gpca$loadings)), nu = 2, nv = 2)
turn <- sign(colSums(fit$v))
gpca$factors[] <- sweep(fit$u %*% diag(fit$d[1:2]), 2, turn, "*")
gpca.dat <- gpca$factors
gpca.dat$dex <- dds$dex
gpca.dat$cell <- dds$cell
save(ggplot(gpca.dat, aes(x = dim1, y = dim2, color = dex, shape = cell)) +
  geom_point(size =3) + coord_fixed() + ggtitle("glmpca - Generalized PCA"), "glmpca.svg", 6, 4.5)

# Draw the MDS plots.
mds <- as.data.frame(colData(vsd))  %>%
         cbind(cmdscale(sampleDistMatrix))
save(ggplot(mds, aes(x = `1`, y = `2`, color = dex, shape = cell)) +
  geom_point(size = 3) + coord_fixed() + ggtitle("MDS with VST data"), "mds_vst.svg", 6, 4.5)
mdsPois <- as.data.frame(colData(dds)) %>%
   cbind(cmdscale(samplePoisDistMatrix))
save(ggplot(mdsPois, aes(x = `1`, y = `2`, color = dex, shape = cell)) +
  geom_point(size = 3) + coord_fixed() + ggtitle("MDS with PoissonDistances"), "mds_poisson.svg", 6, 4.5)

write.csv(data.frame(sample = colnames(dds), dex = dds$dex, cell = dds$cell,
                     PC1 = pcaData$PC1, PC2 = pcaData$PC2,
                     glm_dim1 = gpca.dat$dim1, glm_dim2 = gpca.dat$dim2,
                     mds_vst_1 = mds$`1`, mds_vst_2 = mds$`2`,
                     mds_poisson_1 = mdsPois$`1`, mds_poisson_2 = mdsPois$`2`),
          "samples.csv", row.names = FALSE)
