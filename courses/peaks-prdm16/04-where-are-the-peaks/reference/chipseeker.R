# The course's own code (lesson 04), each figure saved, and the tables the other programs write.
suppressPackageStartupMessages({
  library(dplyr); library(stringr)  # the parts of tidyverse the course uses
  library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(ggplot2)
})
draw <- function(file, plot, w = 7, h = 5) { svg(file, w, h); print(plot); invisible(dev.off()) }

# Read the peaks and the genes.
sample_files <- list.files(path = "./data", pattern = "narrowPeak$", full.names = T)
vars <- basename(sample_files) %>% str_remove("_peaks.narrowPeak")
for (r in 1:length(sample_files)) {
  assign(vars[r], ChIPpeakAnno::toGRanges(sample_files[r], format = "narrowPeak", header = FALSE))
}
# The Bioconductor packages hold the two databases of data/, in the same versions.
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
samples_list <- list(
  WT1 = WT_H3K27ac_ChIPseq_REP1, WT2 = WT_H3K27ac_ChIPseq_REP2, WT3 = WT_H3K27ac_ChIPseq_REP3,
  cKO1 = cKO_H3K27ac_ChIPseq_REP1, cKO2 = cKO_H3K27ac_ChIPseq_REP2, cKO3 = cKO_H3K27ac_ChIPseq_REP3)

# Name the nearest gene and the feature of each peak.
annot_WT1 <- annotatePeak(WT_H3K27ac_ChIPseq_REP1, tssRegion = c(-3000, 3000), TxDb = txdb, annoDb = "org.Mm.eg.db", verbose = FALSE)
cat(sprintf("WT1: %d of %d peaks annotated\n", length(annot_WT1@anno), length(WT_H3K27ac_ChIPseq_REP1)))

# Count the features.
stat <- annot_WT1@annoStat
cat(sprintf("%s %s%%\n", stat$Feature, round(stat$Frequency, 2)), sep = "")

# Draw the features as a pie.
svg("pie.svg", 7, 5); plotAnnoPie(annot_WT1); invisible(dev.off())

# Draw them as a bar.
draw("features.svg", plotAnnoBar(annot_WT1))

# Draw which features a peak has at once.
draw("together.svg", upsetplot(annot_WT1), 9, 5)
detail <- annot_WT1@detailGenomicAnnotation
sets <- c(genic = "genic", Intergenic = "intergenic", Promoter = "promoter", fiveUTR = "five_prime_utr", threeUTR = "three_prime_utr",
          Exon = "exon", Intron = "intron", downstream = "downstream", distal_intergenic = "distal")
together <- as.data.frame(table(apply(as.matrix(detail[, names(sets)]), 1, function(x) paste(sets[x], collapse = "&"))), stringsAsFactors = FALSE)
names(together) <- c("combination", "count")
together <- together[order(-together$count), ]
cat(sprintf("%s %d\n", head(together$combination, 3), head(together$count, 3)), sep = "")

# Draw how far the peaks are from the start of a gene.
draw("distance.svg", plotDistToTSS(annot_WT1))

# Compare the six samples.
peakAnnoList <- lapply(samples_list, annotatePeak, TxDb = txdb, tssRegion = c(-3000, 3000), annoDb = "org.Mm.eg.db", verbose = FALSE)
draw("features_all.svg", plotAnnoBar(peakAnnoList))
draw("distance_all.svg", plotDistToTSS(peakAnnoList))
# plotDistToTSS keeps its numbers to itself, so they are counted here as it counts them.
bins <- c("0-1 kb", "1-3 kb", "3-5 kb", "5-10 kb", "10-100 kb", ">100 kb")
distances <- bind_rows(lapply(names(peakAnnoList), function(n) {
  d <- peakAnnoList[[n]]@anno$distanceToTSS
  bin <- cut(abs(d), c(0, 1000, 3000, 5000, 10000, 1e5, Inf), labels = bins, include.lowest = TRUE)
  side <- function(s) as.vector(table(bin[sign(d) == s]) + table(bin[d == 0]) / 2) / length(d) * 100
  data.frame(key = paste(n, rep(c("upstream", "downstream"), each = 6), bins), percent = c(side(-1), side(1)))
}))
near <- sapply(names(samples_list), function(n) round(sum(distances$percent[distances$key %in% paste(n, c("upstream", "downstream"), "0-1 kb")]), 1))
cat(sprintf("within 1 kb of a start: WT %s, cKO %s\n", paste(near[1:3], collapse = " "), paste(sprintf("%.1f", near[4:6]), collapse = " ")))

# Count the peaks around the start of every gene.
promoter <- getPromoters(TxDb = txdb, upstream = 2000, downstream = 2000)
cat(sprintf("promoters %d\n", length(promoter)))
tagMatrixList <- lapply(samples_list, getTagMatrix, windows = promoter)
tagMatrix_wt1 <- tagMatrixList$WT1

# Draw the average profile.
set.seed(1)
draw("profile.svg", plotAvgProf(tagMatrix_wt1, xlim = c(-2000, 2000), xlab = "Genomic Region (5'->3')", ylab = "Read Count Frequency",
                                conf = 0.95, resample = 1000))

# Draw every promoter as a row.
# tagHeatmap() needs more than 6 GB for one sample, as it draws each of 59 million values as a tile. This draws the
# same matrix in the same order and colours with base R, after averaging the rows down to 800 and the bases to 400.
heatmap <- function(m, title = "") {
  m <- m[order(rowSums(m), decreasing = TRUE), ]
  row <- ceiling(seq_len(nrow(m)) * 800 / nrow(m)); column <- ceiling(seq_len(ncol(m)) * 400 / ncol(m))
  m <- rowsum(m, row) / as.vector(table(row))
  m <- t(rowsum(t(m), column) / as.vector(table(column)))
  colours <- colorRampPalette(c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B"))(256)
  image(seq(-2000, 2000, length.out = 400), 1:800, t(m[800:1, ]), col = colours, zlim = c(0, 1), useRaster = TRUE, yaxt = "n", xlab = "", ylab = "", main = title)
}
png("heatmap.png", 700, 500); heatmap(tagMatrix_wt1); invisible(dev.off())

# Compare the profiles of the six samples.
draw("profiles.svg", plotAvgProf(tagMatrixList, xlim = c(-2000, 2000)))
# The course draws the genes again 500 times; 100 take two minutes and give the same picture.
draw("profiles_apart.svg", plotAvgProf(tagMatrixList, xlim = c(-2000, 2000), conf = 0.95, resample = 100, facet = "row"), 7, 10)
png("heatmaps.png", 1500, 500); par(mfrow = c(1, 6), mar = c(4, 2, 3, 1))
for (n in names(tagMatrixList)) heatmap(tagMatrixList[[n]], n)
invisible(dev.off())
cat("peaks over the start itself:", paste(names(tagMatrixList), sapply(tagMatrixList, function(m) sum(m[, 2001])), collapse = ", "), "\n")

# Save the results.
a <- annot_WT1@anno
feature <- a$annotation
feature[grepl("^Exon", feature)] <- ifelse(grepl("exon 1 of", feature[grepl("^Exon", feature)]), "1st Exon", "Other Exon")
feature[grepl("^Intron", feature)] <- ifelse(grepl("intron 1 of", feature[grepl("^Intron", feature)]), "1st Intron", "Other Intron")
feature <- sub("<=300bp", "<=300", feature, fixed = TRUE)
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE, na = "")
save(data.frame(peak = names(a), feature = feature, distance = a$distanceToTSS, gene = a$geneId, symbol = a$SYMBOL), "annotated.csv")
shares <- bind_rows(lapply(names(peakAnnoList), function(n) data.frame(key = paste(n, peakAnnoList[[n]]@annoStat$Feature), percent = peakAnnoList[[n]]@annoStat$Frequency)))
save(shares, "features.csv")
save(distances, "distances.csv")
save(together, "combinations.csv")
save(data.frame(pos = -2000:2000, sapply(tagMatrixList, function(m) colSums(m) / sum(m)), check.names = FALSE), "profiles.csv")
cat(sprintf("saved annotated.csv (%d peaks), features.csv, distances.csv, combinations.csv and profiles.csv\n", length(a)))
