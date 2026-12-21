# Which genes change? Read counts of mouse cerebellum before and 4 and 8 days
# after influenza infection, tested gene by gene with DESeq2's model.
#
# Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
library(biolang)

counts_all <- read.csv("data/GSE96870_counts_cerebellum.csv")
samples <- read.csv("data/GSE96870_coldata_cerebellum.csv")
genes_info <- read.delim("data/GSE96870_rowranges.tsv", quote = "", colClasses = c(ENTREZID = "character"))

# Put the samples in order and leave out genes with too few reads.
# As in the last lesson: grouped by sex and day, and a gene needs more than 5
# reads over all 22 samples.
groups <- c("Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8")
samples$Label <- paste(samples$sex, samples$time, samples$mouse, sep = "_")
samples$Group <- paste(samples$sex, samples$time, sep = "_")
info <- samples[order(match(samples$Group, groups)), ]
names <- info$sample
counts <- counts_all[rowSums(counts_all[names]) > 5, c("gene", names)]
rownames(counts) <- NULL
cat(sprintf("genes %d samples %d\n", nrow(counts), length(names)))

# Fit the model.
# The design ~ sex + time: one coefficient for male against female, and one
# each for day 4 and day 8 against day 0. The fit works out the size factors,
# each gene's dispersion, and shrinks the dispersions towards a trend.
design <- bl$model_matrix(info, "~ sex + time", list(rows = "sample", reference = list(sex = "Female", time = "Day0")))
cat(sprintf("coefficients [%s]\n", paste(unlist(bl$colnames(design)), collapse = ", ")))
fit <- bl$nb_fit(counts, design)
invisible(bl$save_png(bl$dispersion_plot(fit, list(width = 700L, height = 700L)), "dispersions.png"))

# Test day 8 against day 0.
# A Wald test of the day 8 coefficient. The model holds sex, so the change is
# the one seen in both sexes.
show <- function(name, s) cat(sprintf("%s: up %d down %d outliers %d low mean %d\n", name,
  as.integer(s$up), as.integer(s$down), as.integer(s$outliers), as.integer(s$low_mean)))
# BioLang's round(): half away from zero, shown without trailing zeros.
bl_round <- function(x, digits) format(sign(x) * floor(abs(x) * 10^digits + 0.5) / 10^digits, digits = 15)
day8 <- bl$nb_test(fit, "timeDay8", list(alpha = 0.1))
show("day 8 against day 0", day8$summary)
results <- as.data.frame(day8$results)
tested <- results[!is.na(results$pvalue), ]
top <- head(tested[order(tested$pvalue), ], 6)
for (i in seq_len(nrow(top))) cat(sprintf("  %s mean %s log2fc %s p %.3e\n", top$gene[i],
  bl_round(top$base_mean[i], 1), bl_round(top$log2fc[i], 3), top$pvalue[i]))

# Test male against female.
# The same fit answers it: only the coefficient changes.
show("male against female", bl$nb_test(fit, "sexMale", list(alpha = 0.1))$summary)

# Leave out no genes before the adjustment.
# By default genes with a low mean are left out of the adjustment of the
# p-values when that finds more genes.
show("day 8, nothing left out", bl$nb_test(fit, "timeDay8", list(alpha = 0.1, filter = FALSE))$summary)

# Draw the changes against the mean.
# plotMA: the log fold change of each gene against its mean, the genes found in
# blue. Then the same with the changes shrunk: genes with few reads tell little,
# so their changes shrink towards 0.
shrunk <- bl$nb_shrink(fit, "timeDay8")
genes <- results
genes$shrunk <- as.data.frame(shrunk$results)$log2fc
ma <- function(column) {
  # plotMA's y range: 1.1 times the 99th percentile of the sizes of the changes.
  edge <- quantile(abs(genes[[column]][!is.na(genes[[column]])]), 0.99, names = FALSE) * 1.1
  bl$ma_plot(genes, list(a = "base_mean", m = column, alpha = 0.1, x_scale = "log10", y_limits = c(-edge, edge),
    title = "", xlabel = "mean of normalized counts", ylabel = "log fold change", width = 700L, height = 700L))
}
invisible(bl$save_png(ma("log2fc"), "ma.png"))
invisible(bl$save_png(ma("shrunk"), "ma_shrunk.png"))

# Draw the ten genes that change most surely.
# Their vst levels, each gene scaled to mean 0 and standard deviation 1, the
# genes clustered and the samples in their order.
ten <- head(tested[order(tested$pvalue), ], 10)
level <- bl$vst(counts, list(nsub = 1000L))
scaled <- t(apply(level[ten$gene, names], 1, function(v) (v - mean(v)) / sd(v)))
invisible(bl$save_svg(bl$clustered_heatmap(unname(scaled), list(
  order = "hierarchical", distance = "euclidean", linkage = "complete", dendrogram = "rows",
  style = "complexheatmap", column_order = info$Label, annotation_order = c("time", "sex"),
  row_labels = ten$gene, col_labels = info$Label, legend_title = "scaled vst",
  column_annotations = list(time = info$time, sex = info$sex),
  annotation_colors = list(time = list(Day0 = "#E69F00", Day4 = "#56B4E9", Day8 = "#009E73"),
                           sex = list(Female = "#CC79A7", Male = "#0072B2")),
  width = 700L, height = 700L)), "top_genes.svg"))

# Save the results.
# Each gene's test with where it lies and what it is.
place <- genes_info[c("gene", "seqnames", "start", "end", "strand", "ENTREZID", "product", "gbkey")]
out <- genes[c("gene", "base_mean", "log2fc", "se", "stat", "pvalue", "padj", "shrunk")]
out <- cbind(out, place[match(out$gene, place$gene), -1])
write.csv(out, "Day8vsDay0.csv", row.names = FALSE, na = "")
write.csv(ten[c("gene", "base_mean", "log2fc", "pvalue", "padj")], "top_genes.csv", row.names = FALSE, na = "")
cat("saved Day8vsDay0.csv, top_genes.csv and the plots\n")
