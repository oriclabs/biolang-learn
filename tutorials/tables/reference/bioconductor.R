# The tables tutorial with Bioconductor's DataFrame and base R: the expected
# output. https://biolang.dev/docs/tutorials/tables.html
suppressPackageStartupMessages(library(S4Vectors))

# Step 1: read the file
genes <- DataFrame(read.csv("data/expression.csv"))
cat(sprintf("rows %d columns %d\n", nrow(genes), ncol(genes)))
cat(sprintf("columns %s\n", toString(colnames(genes))))
cat(sprintf("first %s %.1f %s\n", genes$gene[1], genes$sample1[1], genes$condition[1]))

# Step 2: choose columns
small <- genes[, c("gene", "sample1", "condition")]
cat(sprintf("selected %s\n", toString(colnames(small))))
colnames(small)[2] <- "expression"
cat(sprintf("renamed %s\n", toString(colnames(small))))

# Step 3: filter rows
cat(sprintf("control %s\n", toString(genes$gene[genes$condition == "control"])))
cat(sprintf("above 10 %s\n", toString(genes$gene[genes$sample1 > 10])))

# Step 4: sort
top <- head(genes[order(-genes$sample1), ], 3)
cat(sprintf("%s %.1f\n", top$gene, top$sample1), sep = "")

# Step 5: add a column
samples <- c("sample1", "sample2", "sample3")
genes$mean <- rowMeans(as.matrix(genes[, samples]))
cat(sprintf("%s mean %.2f\n", genes$gene[1:3], genes$mean[1:3]), sep = "")

# Step 6: group and summarize
by_condition <- split(genes$mean, genes$condition)
for (name in names(by_condition)) {
  values <- by_condition[[name]]
  cat(sprintf("%s genes %d mean %.2f highest %.2f\n", name, length(values), mean(values), max(values)))
}

# Step 7: join two tables
places <- DataFrame(gene = c("BRCA1", "TP53", "EGFR"), chromosome = c("chr17", "chr17", "chr7"))
joined <- merge(genes, places, by = "gene", sort = FALSE)
cat(sprintf("%s %s %.1f\n", joined$gene, joined$chromosome, joined$sample1), sep = "")
cat(sprintf("no chromosome %d\n", sum(!genes$gene %in% places$gene)))

# Step 8: one row for each measurement, and back
long <- stack(as.data.frame(genes[, samples]))
long$gene <- rep(genes$gene, length(samples))
cat(sprintf("long rows %d\n", nrow(long)))
first <- long[long$gene == "BRCA1", ]
cat(sprintf("%s %s %.1f\n", first$gene, first$ind, first$values), sep = "")
cat(sprintf("wide rows %d\n", nrow(reshape(long, idvar = "gene", timevar = "ind", direction = "wide"))))

# Step 9: put it together and save
treated <- genes[genes$condition == "treatment", ]
result <- treated[order(-treated$mean), c("gene", "mean", "pvalue")]
write.csv(as.data.frame(result), "out/bioconductor-treated.csv", row.names = FALSE)
saved <- read.csv("out/bioconductor-treated.csv")
cat(sprintf("saved %d rows, highest %s\n", nrow(saved), saved$gene[1]))
