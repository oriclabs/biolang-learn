# The RNA-seq tutorial with DESeq2's size factors and limma: the expected output.
# https://biolang.dev/docs/tutorials/rnaseq-de.html
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
})

# Step 1: read the counts and the samples
counts <- as.matrix(read.delim("data/airway_counts.tsv", row.names = "gene"))
samples <- read.delim("data/airway_samples.tsv", row.names = "sample", stringsAsFactors = TRUE)
cat(sprintf("genes %d samples %d\n", nrow(counts), ncol(counts)))

# Step 2: leave out genes with hardly any reads
counts <- counts[rowSums(counts >= 10) >= 4, ] # at least 10 reads in at least 4 samples
cat(sprintf("genes left %d\n", nrow(counts)))

# Step 3: how deeply was each sample sequenced?
totals <- colSums(counts)
factors <- estimateSizeFactorsForMatrix(counts)
cat(sprintf("%s %.1f million reads, factor %.3f\n", colnames(counts), totals / 1e6, factors), sep = "")

# Step 4: make the samples comparable
logs <- log2(sweep(counts, 2, factors * mean(totals), "/") * 1e6 + 1)
cat(sprintf("%s %.2f %.2f\n", rownames(logs)[1], logs[1, 1], logs[1, 2]))

# Step 5: describe the experiment
samples$dex <- relevel(samples$dex, "untrt")
design <- model.matrix(~ cell + dex, samples)

# Step 6: test every gene
fit <- eBayes(lmFit(logs, design))
results <- topTable(fit, coef = "dextrt", number = Inf, sort.by = "none")
changed <- results[results$adj.P.Val < 0.05, ]
cat(sprintf("tested %d changed %d\n", nrow(results), nrow(changed)))

# Step 7: up or down, and by how much?
cat(sprintf("at least doubled %d\n", sum(changed$logFC >= 1)))
cat(sprintf("at least halved %d\n", sum(changed$logFC <= -1)))

# Step 8: look at genes named in the paper
known <- c(DUSP1 = "ENSG00000120129", PER1 = "ENSG00000179094", TSC22D3 = "ENSG00000157514", CRISPLD2 = "ENSG00000103196")
r <- results[known, ]
cat(sprintf("%s %.1f times, adjusted p %.5f\n", names(known), 2^r$logFC, r$adj.P.Val), sep = "")

# Step 9: save the genes that changed
write.csv(changed, "out/bioconductor-changed.csv")
cat(sprintf("saved %d genes\n", nrow(read.csv("out/bioconductor-changed.csv"))))
