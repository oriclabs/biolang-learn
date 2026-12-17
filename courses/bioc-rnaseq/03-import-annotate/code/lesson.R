# Importing and annotating the data: read counts of mouse cerebellum, the samples and the
# genes read from three files, checked against each other and kept together, as the course
# builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.
# Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
# 4 and 8 days after influenza infection.
library(biolang)
words <- function(x) paste(x, collapse = " ")

# Read the counts.
# BioLang reads the files; base R holds them.
counts <- bl$read_csv("data/GSE96870_counts_cerebellum.csv")
count_samples <- setdiff(names(counts), "gene")
cat(sprintf("counts %d genes x %d samples\n", nrow(counts), length(count_samples)))

# Read the sample information.
coldata <- bl$read_csv("data/GSE96870_coldata_cerebellum.csv")
cat(sprintf("coldata %d samples x %d columns\n", nrow(coldata), ncol(coldata) - 1))

# Read the gene information.
rowranges <- bl$read_tsv("data/GSE96870_rowranges.tsv")
cat(sprintf("rowranges %d genes x %d columns\n", nrow(rowranges), ncol(rowranges) - 1))
kinds <- as.data.frame(table(rowranges$gbkey), stringsAsFactors = FALSE)
names(kinds) <- c("gbkey", "genes")
kinds <- kinds[order(kinds$gbkey, method = "radix"), ]
cat(sprintf("kinds of gene: %s\n", paste(kinds$gbkey, kinds$genes, collapse = ", ")))

# Check that the names match.
cat(sprintf("samples in the same order: %s\n", tolower(identical(count_samples, coldata$sample))))
cat(sprintf("genes in the same order: %s\n", tolower(identical(counts$gene, rowranges$gene))))
coldata <- coldata[match(count_samples, coldata$sample), ]
cat(sprintf("samples in the same order now: %s\n", tolower(identical(count_samples, coldata$sample))))

# Put them together.
make_se <- function(assay, row_data, col_data) {
  samples <- setdiff(names(assay), "gene")
  if (!identical(samples, col_data$sample))
    stop(sprintf("the samples of the counts (%d) are not the samples of colData (%d)", length(samples), nrow(col_data)))
  if (!identical(assay$gene, row_data$gene)) stop("the genes of the counts are not the genes of rowRanges, in order")
  list(assay = assay, row_data = row_data, col_data = col_data)
}
se <- make_se(counts, rowranges, coldata)
cat(sprintf("se %d genes x %d samples\n", nrow(se$assay), nrow(se$col_data)))
cat(tryCatch(make_se(counts, rowranges, coldata[1:3, ]), error = function(e) paste("refused:", conditionMessage(e))), "\n", sep = "")
cat(tryCatch(make_se(counts, rowranges[c(2:nrow(rowranges), 1), ], coldata), error = function(e) paste("refused:", conditionMessage(e))), "\n", sep = "")

# Look inside.
cat(sprintf("first gene %s: %s\n", se$assay$gene[1], words(unlist(se$assay[1, count_samples[1:6]]))))
groups <- c("Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8")
col_data <- se$col_data
col_data$Label <- paste(col_data$sex, col_data$time, col_data$mouse, sep = "_")
col_data$Group <- paste(col_data$sex, col_data$time, sep = "_")
col_data <- col_data[order(match(col_data$Group, groups)), ]
se$col_data <- col_data
se$assay <- se$assay[, c("gene", col_data$sample)]
cat(sprintf("labels in order: %s\n", words(se$col_data$Label)))

# Answer the course's questions.
infected <- se$col_data[se$col_data$infection == "InfluenzaA", ]
others <- se$col_data[se$col_data$infection == "NonInfected", ]
cat(sprintf("InfluenzaA %d, NonInfected %d\n", nrow(infected), nrow(others)))
first500 <- se$assay[1:500, ]
summary_of <- function(v) sprintf("min %.2f q1 %.2f median %.2f mean %.2f q3 %.2f max %.2f",
  min(v), quantile(v, 0.25), median(v), mean(v), quantile(v, 0.75), max(v))
cat(sprintf("infected: %s\n", summary_of(rowMeans(first500[infected$sample]))))
cat(sprintf("not infected: %s\n", summary_of(rowMeans(first500[others$sample]))))
cd <- se$col_data
cat(sprintf("female, infected, day 8: %d\n", sum(cd$sex == "Female" & cd$infection == "InfluenzaA" & cd$time == "Day8")))

# Keep the mRNA genes.
cat(sprintf("mRNA genes %d x %d samples\n", sum(se$row_data$gbkey == "mRNA"), nrow(se$col_data)))

# Look up genes.
cat(sprintf("Entrez 497097 is %s\n", words(rowranges$gene[as.character(rowranges$ENTREZID) == "497097"])))
keys <- c("10", "100", "1000", "10000", "100008586", "10001")
for (g in bl$ncbi_summary(as.list(keys), "gene")) {
  other <- strsplit(g$otheraliases, ", ")[[1]]
  names <- c(sort(other[other != ""], method = "radix"), g$name)
  cat(sprintf("  %s: first %s, last %s, all %s\n", g$uid, names[1], names[length(names)], words(names)))
}

# Save the results.
write.csv(se$col_data[, c("sample", "Label", "Group", "sex", "time", "infection", "mouse")], "samples.csv", row.names = FALSE)
write.csv(kinds, "gene_types.csv", row.names = FALSE)
cat("saved samples.csv gene_types.csv\n")
