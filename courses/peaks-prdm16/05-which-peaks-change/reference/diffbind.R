# The course's own code (lesson 05), each figure saved, and the tables the other programs write.
suppressPackageStartupMessages({ library(DiffBind); library(dplyr) })
draw <- function(file, code) {
  if (grepl("png$", file)) png(file, 7, 7, units = "in", res = 150) else svg(file, 7, 7)
  x <- code; if (inherits(x, "trellis")) print(x)
  invisible(dev.off())
}
save <- function(table, file) write.csv(table, file, row.names = FALSE, quote = FALSE)

# Read the counts.
dbObj <- readRDS("data/dbObj.rds")
info <- dba.show(dbObj)
libsizes <- cbind(LibReads = info$Reads, FRiP = info$FRiP, peakReads = round(info$Reads * info$FRiP))
rownames(libsizes) <- info$ID
cat(sprintf("%d sites in %d samples\n", nrow(dbObj$binding), nrow(info)))
print(libsizes)
save(data.frame(sample = info$ID, reads = info$Reads, frip = info$FRiP, peak_reads = libsizes[, "peakReads"]), "samples.csv")

# Compare the samples in two dimensions.
draw("pca.svg", dba.plotPCA(dbObj, attributes = DBA_CONDITION, label = DBA_ID, score = DBA_SCORE_NORMALIZED, labelSize = 0.6))
# DiffBind draws the PCA and does not return it; this gives the same points. The axes are turned so that WT_REP1 is at the upper left.
normalised <- dba.peakset(dbObj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)[, info$ID]
logs <- log2(pmax(as.matrix(normalised), 1))
pca <- function(values, name) {
  p <- prcomp(t(values)); share <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
  cat(sprintf("%s: PC1 %s%%, PC2 %s%%\n", name, share[1], share[2]))
  axis <- function(i) p$x[, i] * sign(p$x[1, i]) * c(-1, 1)[i]
  data.frame(sample = rownames(p$x), PC1 = axis(1), PC2 = axis(2))
}
save(pca(logs, "all sites"), "pca.csv")

# Draw how alike the samples are.
draw("correlation.svg", alike <- dba.plotHeatmap(dbObj, ColAttributes = DBA_TISSUE, score = DBA_SCORE_NORMALIZED))
# dba.plotHeatmap returns two decimals; the table holds them all.
exact <- cor(logs)
stopifnot(all(abs(alike[info$ID, info$ID] - exact) < 0.0051))
save(data.frame(sample = info$ID, exact), "correlation.csv")

# Test every site for a change.
dbObj <- dba.contrast(dbObj, categories = DBA_CONDITION)
dbObj <- dba.analyze(dbObj, method = DBA_ALL_METHODS, bGreylist = FALSE, bBlacklist = FALSE)
de_summary <- dba.show(dbObj, bContrasts = T, th = 0.05)
print(de_summary)

# Compare the two tests.
draw("venn.svg", dba.plotVenn(dbObj, contrast = 1, method = DBA_ALL_METHODS))
report <- function(method) {
  r <- dba.report(dbObj, method = method, contrast = 1, th = 1)
  out <- as.data.frame(r); out$site <- as.integer(names(r)); out[order(out$site), ]
}
deseq <- report(DBA_DESEQ2); edger <- report(DBA_EDGER)
both <- function(limit) length(intersect(deseq$site[deseq$FDR <= limit], edger$site[edger$FDR <= limit]))
changed <- data.frame(cutoff = c(0.01, 0.05, 0.1))
changed$edger <- sapply(changed$cutoff, function(limit) sum(edger$FDR <= limit))
changed$deseq2 <- sapply(changed$cutoff, function(limit) sum(deseq$FDR <= limit))
changed$both <- sapply(changed$cutoff, both)
cat(sprintf("FDR %s: edgeR %d, DESeq2 %d, both %d\n", changed$cutoff, changed$edger, changed$deseq2, changed$both), sep = "")
save(changed, "changed.csv")
# DiffBind gives edgeR a dispersion it worked out before. This is edgeR on the same counts with its own.
counts <- sapply(dbObj$peaks, function(p) pmax(p$Reads - p$cReads, 0))
counts <- counts[rowSums(counts) > 0, ]
own <- edgeR::glmQLFTest(edgeR::glmQLFit(counts, model.matrix(~ info$Condition == "cKO"), lib.size = info$Reads))
own <- p.adjust(own$table$PValue, "BH")
cat(sprintf("FDR %s: edgeR by itself %d\n", changed$cutoff, sapply(changed$cutoff, function(limit) sum(own <= limit))), sep = "")

# Draw the samples again, by the changed sites only.
draw("pca_changed.svg", dba.plotPCA(dbObj, contrast = 1, method = DBA_DESEQ2, attributes = DBA_CONDITION, label = DBA_ID))
save(pca(logs[deseq$site[deseq$FDR <= 0.05], ], "changed sites"), "pca_changed.csv")

# Draw the change against the strength.
draw("ma.png", dba.plotMA(dbObj, method = DBA_DESEQ2))

# Draw the change against the evidence.
draw("volcano.png", dba.plotVolcano(dbObj, contrast = 1))

# Draw the most variable sites as a heatmap.
hmap <- colorRampPalette(c("red", "black", "green"))(n = 13)
draw("heatmap.svg", readscores <- dba.plotHeatmap(dbObj, correlations = FALSE, scale = "row", colScheme = hmap))
shown <- as.data.frame(readscores)
key <- function(t) paste(t$seqnames, t$start, t$end)
shown$site <- match(key(shown), key(deseq))
cat(sprintf("%d sites in the heatmap, %d of them changed\n", nrow(shown), sum(deseq$FDR[shown$site] <= 0.05)))
shown <- shown[order(shown$site), ]
save(data.frame(site = shown$site, t(scale(t(logs[shown$site, ])))), "heatmap.csv")

# Save the results.
res_deseq <- dba.report(dbObj, method = DBA_DESEQ2, contrast = 1, th = 1)
print(res_deseq)
out <- as.data.frame(res_deseq)
write.table(out, file = "cKO_vs_WT_deseq2.txt", sep = "\t", quote = F, row.names = F)
cKO_enrich <- out %>% filter(FDR < 0.05 & Fold > 0) %>% dplyr::select(seqnames, start, end)
WT_enrich <- out %>% filter(FDR < 0.05 & Fold < 0) %>% dplyr::select(seqnames, start, end)
write.table(cKO_enrich, file = "cKO_enriched.bed", sep = "\t", quote = F, row.names = F, col.names = F)
write.table(WT_enrich, file = "WT_enriched.bed", sep = "\t", quote = F, row.names = F, col.names = F)
cat(sprintf("stronger in cKO %d, stronger in WT %d\n", nrow(cKO_enrich), nrow(WT_enrich)))
columns <- function(t) data.frame(site = t$site, chrom = t$seqnames, start = t$start, end = t$end, conc = t$Conc, conc_cko = t$Conc_cKO, conc_wt = t$Conc_WT, fold = t$Fold, pvalue = t$p.value, padj = t$FDR)
save(columns(deseq), "deseq2.csv")
save(data.frame(site = edger$site, fold = edger$Fold, pvalue = edger$p.value, padj = edger$FDR), "edger.csv")
