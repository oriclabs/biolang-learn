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

# How many patients are in each group?
first <- read.maf("data/APL_primary.maf.gz", verbose = FALSE)
second <- read.maf("data/APL_relapse.maf.gz", verbose = FALSE)
compared <- mafCompare(m1 = first, m2 = second, m1Name = "primary", m2Name = "relapse", minMut = 5)
print(compared$SampleSummary)

# Which genes differ between the two groups?
relapse <- with(as.data.frame(compared$results), data.frame(gene = Hugo_Symbol, primary, relapse, odds_ratio = or, lower = ci.low, upper = ci.up, p = pval, p_adjusted = adjPval))
print(relapse)
write.csv(relapse, "relapse.csv", row.names = FALSE)
draw(ggplot(relapse[relapse$odds_ratio > 0, ], aes(odds_ratio, factor(gene, rev(gene)))) + geom_vline(xintercept = 1, linetype = "dashed") + geom_pointrange(aes(xmin = lower, xmax = upper)) + scale_x_log10() + labs(x = "odds ratio", y = NULL), "relapse.svg", 6, 3.4)
size <- compared$SampleSummary$SampleSize
shares <- rbind(data.frame(gene = relapse$gene, group = "primary", percent = 100 * relapse$primary / size[1]), data.frame(gene = relapse$gene, group = "relapse", percent = 100 * relapse$relapse / size[2]))
draw(ggplot(shares, aes(factor(gene, relapse$gene), percent, fill = group)) + geom_col(position = "dodge") + scale_fill_manual(values = c("#2a78d6", "#eb6834")) + labs(x = NULL, y = "percent of patients"), "shares.svg", 6.2, 3.4)

# Does a type of leukaemia have its own mutations?
laml <- read.maf("data/tcga_laml.maf.gz", clinicalData = "data/tcga_laml_annot.tsv", verbose = FALSE)
types <- as.data.frame(clinicalEnrichment(laml, clinicalFeature = "FAB_classification")$groupwise_comparision)
types <- types[types$p_value < 0.05, ]
count <- function(text) as.integer(sub(" of.*", "", text))
total <- function(text) as.integer(sub(".* of ", "", text))
found <- data.frame(what = paste(types$Hugo_Symbol, types$Group1), inside = count(types$n_mutated_group1), outside = count(types$n_mutated_group2), odds_ratio = types$OR, p = types$p_value, p_adjusted = types$fdr)
print(found)
write.csv(found, "types.csv", row.names = FALSE)
bars <- rbind(data.frame(what = found$what, group = "in this type", percent = 100 * found$inside / total(types$n_mutated_group1)), data.frame(what = found$what, group = "in all others", percent = 100 * found$outside / total(types$n_mutated_group2)))
draw(ggplot(bars, aes(factor(what, found$what), percent, fill = group)) + geom_col(position = "dodge") + scale_fill_manual(values = c("#b8b8b8", "#2a78d6")) + labs(x = NULL, y = "percent of patients") + theme(axis.text.x = element_text(angle = 45, hjust = 1)), "types.svg", 6.2, 3.6)

# Why do the odds ratios differ a little?
# fisher.test(), which maftools uses, ends its search for the ratio early.

# Are these the numbers of the maftools guide?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
