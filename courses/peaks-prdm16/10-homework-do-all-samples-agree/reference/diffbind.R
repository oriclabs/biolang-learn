# The course's own tools (lessons 05 and 07 and the answer key to day 2), put to the questions of this homework.
suppressPackageStartupMessages({
  library(DiffBind); library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(ggplot2)
})
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Read the reads at every site.
dbObj <- readRDS("data/dbObj.rds")
samples <- dba.show(dbObj)$ID
normalised <- dba.peakset(dbObj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
place <- dbObj$peaks[[1]]
site <- sprintf("%s:%d-%d", place$Chr, as.integer(place$Start), as.integer(place$End))
cat(sprintf("%d sites in %d samples\n", length(site), length(samples)))

# Look at the three sites in all six samples.
asked <- c("chr13:64400764-64401164", "chr1:131492210-131492610", "chr7:130677389-130677789")
at <- match(asked, site)
shown <- do.call(rbind, lapply(seq_along(asked), function(i)
  data.frame(site = asked[i], sample = samples, reads = unlist(normalised[at[i], samples]))))
for (a in asked) with(shown[shown$site == a, ], cat(sprintf("%s: %s\n", a, paste(sample, round(reads), collapse = ", "))))
shown$group <- sub("_.*", "", shown$sample)
svg("three_sites.svg", 9, 4)
print(ggplot(transform(shown, site = factor(site, asked), name = factor(sub("_REP", " ", sample), sub("_REP", " ", samples))), aes(name, reads, fill = group)) +
  geom_col() + facet_wrap(~site) + scale_fill_manual(values = c(WT = "#0000B2", cKO = "#FF8C00")) + theme_bw() + labs(x = "", y = "Reads, less the control", fill = ""))
invisible(dev.off())

# Test them.
dbObj <- dba.contrast(dbObj, categories = DBA_CONDITION)
dbObj <- dba.analyze(dbObj, method = DBA_DESEQ2, bGreylist = FALSE, bBlacklist = FALSE)
report <- dba.report(dbObj, method = DBA_DESEQ2, contrast = 1, th = 1)
report <- as.data.frame(report)[order(as.integer(names(report))), ]
mean_of <- function(g) sapply(asked, function(a) mean(shown$reads[shown$site == a & shown$group == g]))
judged <- data.frame(site = asked, times = mean_of("cKO") / mean_of("WT"), pvalue = report$p.value[at], fdr = report$FDR[at])
with(judged, cat(sprintf("%s: cKO over WT %.2f, p-value %.1e, FDR %.4f\n", site, times, pvalue, fdr), sep = ""))

# See how many sites lie near the limit.
low <- c(0, 0.01, 0.04, 0.05, 0.06); high <- c(0.01, 0.04, 0.05, 0.06, 0.1)
limits <- data.frame(range = paste(low, "to", high), sites = mapply(function(a, b) sum(report$FDR <= b & (report$FDR > a | a == 0)), low, high))
with(limits, cat(sprintf("FDR %s: %d sites\n", range, sites), sep = ""))

# Name the kind of place of every changed site.
listed <- function(file, name) { t <- read.table(file); GRanges(t[[1]], IRanges(t[[2]], t[[3]]), change = name) }
changed <- c(listed("data/cKO_enriched.bed", "up"), listed("data/WT_enriched.bed", "down"))
annotated <- as.data.frame(annotatePeak(changed, tssRegion = c(-3000, 3000), TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene, verbose = FALSE))
kind <- sub("Downstream.*", "Downstream", sub("Promoter.*", "Promoter", annotated$annotation))
kind <- ifelse(grepl("^Exon", kind), "Exon", ifelse(grepl("^Intron.*intron 1 of", kind), "1st Intron", ifelse(grepl("^Intron", kind), "Other Intron", kind)))
is_up <- annotated$change == "up"
cat(sprintf("%d sites stronger in cKO, %d weaker\n", sum(is_up), sum(!is_up)))

# Test the difference between the two lists.
places <- do.call(rbind, lapply(c("Promoter", "5' UTR", "3' UTR", "Exon", "1st Intron", "Other Intron", "Downstream", "Distal Intergenic"), function(k) {
  u <- sum(is_up & kind == k); d <- sum(!is_up & kind == k)
  data.frame(place = k, up = u, down = d, up_percent = 100 * u / sum(is_up), down_percent = 100 * d / sum(!is_up),
             pvalue = fisher.test(matrix(c(u, sum(is_up) - u, d, sum(!is_up) - d), 2))$p.value)
}))
with(places, cat(sprintf("%s: %d up (%.1f%%), %d down (%.1f%%), p-value %.1e\n", place, up, up_percent, down, down_percent, pvalue), sep = ""))
away <- abs(annotated$distanceToTSS)
distances <- data.frame(measure = "distance", up = median(away[is_up]), down = median(away[!is_up]), pvalue = wilcox.test(away[is_up], away[!is_up])$p.value)
with(distances, cat(sprintf("median distance to a start: %.0f up, %.0f down, p-value %.1e\n", up, down, pvalue)))

# Save the results.
save(data.frame(key = paste(shown$site, shown$sample), reads = shown$reads), "reads.csv")
save(judged, "judged.csv")
save(limits, "limits.csv")
save(places, "places.csv")
save(distances, "distances.csv")
cat("saved reads.csv judged.csv limits.csv places.csv distances.csv\n")
