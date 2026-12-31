# The lesson in R, written by us: maftools, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressMessages({
  library(maftools)
  library(ggplot2)
})
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# What does the file hold?
laml <- read.maf("data/tcga_laml.maf.gz", clinicalData = NULL, verbose = FALSE)
print(laml)
everything <- rbind(laml@data, laml@maf.silent)

# Which kinds of changes are there?
by_patient <- as.data.frame(getSampleSummary(laml))
patients <- levels(everything$Tumor_Sample_Barcode)
counts <- by_patient[match(patients, by_patient$Tumor_Sample_Barcode), -1]
counts[is.na(counts)] <- 0
kinds <- data.frame(kind = colnames(counts), variants = colSums(counts), mean = colMeans(counts), median = apply(counts, 2, median))
print(kinds, row.names = FALSE)
write.csv(kinds, "kinds.csv", row.names = FALSE)
draw(ggplot(kinds[kinds$kind != "total", ], aes(reorder(kind, variants), variants)) + geom_col(fill = "#2a78d6") + coord_flip() + labs(x = NULL), "kinds.svg")

# How many does each patient have?
samples <- data.frame(patient = patients, variants = counts$total)
write.csv(samples[order(samples$patient), ], "samples.csv", row.names = FALSE)
numbered <- data.frame(rank = seq_along(patients), variants = sort(counts$total, decreasing = TRUE))
draw(ggplot(numbered, aes(rank, variants)) + geom_col(fill = "#2a78d6") + geom_hline(yintercept = median(counts$total), linetype = "dashed") + labs(x = "patients, from most to fewest"), "patients.svg")

# Which genes are changed most often?
genes <- as.data.frame(getGeneSummary(laml))
top <- head(data.frame(gene = genes$Hugo_Symbol, variants = genes$total, patients = genes$MutatedSamples, percent = 100 * genes$MutatedSamples / length(patients)), 10)
print(top)
write.csv(top, "genes.csv", row.names = FALSE)
svg("genes.svg", width = 9, height = 4.5)
oncoplot(laml, top = 10)
invisible(dev.off())

# Which bases are exchanged?
bases <- titv(laml, plot = FALSE, useSyn = TRUE)
shares <- as.data.frame(bases$fraction.contribution)[, -1]
changes <- data.frame(change = colnames(shares), variants = colSums(as.data.frame(bases$raw.counts)[, -1]), percent = colMeans(shares))
changes <- changes[order(changes$change), ]
print(changes, row.names = FALSE)
write.csv(changes, "changes.csv", row.names = FALSE)
draw(ggplot(stack(shares), aes(factor(ind, sort(colnames(shares))), values)) + geom_boxplot() + labs(x = NULL, y = "percent of a patient's changes"), "changes.svg")

# Which cells carry the change?
shown <- as.data.frame(laml@data)
shown <- shown[shown$Hugo_Symbol %in% top$gene & !is.na(shown$i_TumorVAF_WU), ]
middle <- aggregate(i_TumorVAF_WU ~ Hugo_Symbol, shown, function(v) c(length(v), median(v)))
middle <- data.frame(gene = middle[, 1], variants = middle[, 2][, 1], median = middle[, 2][, 2])
print(middle)
write.csv(middle, "vaf.csv", row.names = FALSE)
draw(ggplot(shown, aes(factor(Hugo_Symbol, top$gene), i_TumorVAF_WU)) + geom_boxplot() + geom_hline(yintercept = 50, linetype = "dashed") + labs(x = NULL, y = "percent of reads with the variant") + theme(axis.text.x = element_text(angle = 45, hjust = 1)), "vaf.svg")

# Are these the numbers of the maftools guide?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
