# The rnaseqGene workflow's "Annotating and exporting results", as its authors wrote it,
# loading gse from data/ rather than from the installed airway package, saving the Gviz plot
# at the workflow's size, and writing the tables the other programs write.
# Changed: the workflow does not run its write.csv (eval=FALSE); here it runs, with the column
# names the other programs use.
suppressPackageStartupMessages({
  library("SummarizedExperiment")
  library("DESeq2")
  library("magrittr")
  library("apeglm")
  library("AnnotationDbi")
  library("org.Hs.eg.db")
  library("Gviz")
})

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
topGene <- rownames(res)[which.min(res$padj)]

# Name the genes.
cat("columns:", paste(columns(org.Hs.eg.db), collapse = " "), "\n")
ens.str <- substr(rownames(res), 1, 15)
res$symbol <- mapIds(org.Hs.eg.db,
                     keys=ens.str,
                     column="SYMBOL",
                     keytype="ENSEMBL",
                     multiVals="first")
res$entrez <- mapIds(org.Hs.eg.db,
                     keys=ens.str,
                     column="ENTREZID",
                     keytype="ENSEMBL",
                     multiVals="first")
resOrdered <- res[order(res$pvalue),]
head(resOrdered)
cat(sprintf("named: %d of %d\n", sum(!is.na(res$symbol)), nrow(res)))
write.csv(data.frame(gene = rownames(res), symbol = res$symbol, entrez = res$entrez), "names.csv",
          row.names = FALSE)

# Save the results.
resOrderedDF <- as.data.frame(resOrdered)[1:100, ]
write.csv(data.frame(gene = rownames(resOrderedDF), base_mean = resOrderedDF$baseMean,
                     log2fc = resOrderedDF$log2FoldChange, se = resOrderedDF$lfcSE,
                     stat = resOrderedDF$stat, pvalue = resOrderedDF$pvalue, padj = resOrderedDF$padj,
                     symbol = resOrderedDF$symbol, entrez = resOrderedDF$entrez),
          file = "results.csv", row.names = FALSE)

# Plot the changes along the genome.
resGR <- lfcShrink(dds, coef="dex_trt_vs_untrt", type="apeglm", format="GRanges")
ens.str <- substr(names(resGR), 1, 15)
resGR$symbol <- mapIds(org.Hs.eg.db, ens.str, "SYMBOL", "ENSEMBL")
window <- resGR[topGene] + 1e6
strand(window) <- "*"
resGRsub <- resGR[resGR %over% window]
naOrDup <- is.na(resGRsub$symbol) | duplicated(resGRsub$symbol)
resGRsub$group <- ifelse(naOrDup, names(resGRsub), resGRsub$symbol)
status <- factor(ifelse(resGRsub$padj < 0.05 & !is.na(resGRsub$padj),
                        "sig", "notsig"))
cat(sprintf("window: %s:%d-%d, %d genes\n", as.character(seqnames(window)), start(window),
            end(window), length(resGRsub)))
write.csv(data.frame(gene = names(resGRsub), chrom = as.character(seqnames(resGRsub)),
                     start = start(resGRsub), end = end(resGRsub),
                     strand = as.character(strand(resGRsub)),
                     log2fc = resGRsub$log2FoldChange, padj = resGRsub$padj,
                     group = resGRsub$group, status = as.character(status)),
          "window.csv", row.names = FALSE)

svg("tracks.svg", width = 7, height = 7)
options(ucscChromosomeNames = FALSE)
g <- GenomeAxisTrack()
a <- AnnotationTrack(resGRsub, name = "gene ranges", feature = status)
d <- DataTrack(resGRsub, data = "log2FoldChange", baseline = 0,
               type = "h", name = "log2 fold change", strand = "+")
plotTracks(list(g, d, a), groupAnnotation = "group",
           notsig = "grey", sig = "hotpink")
invisible(dev.off())
