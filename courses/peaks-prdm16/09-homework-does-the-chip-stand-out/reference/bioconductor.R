# The course's own answer key (Day 1), each figure saved, and the tables the other programs write.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(ggplot2)  # the parts of tidyverse the course uses
  library(pheatmap); library(RColorBrewer); library(DESeq2); library(ggrepel); library(ChIPpeakAnno); library(UpSetR)
})

# Read the reads of the ChIP and input samples.
counts_input <- read.delim("data/multiBAMsummary.tab", sep = "\t")
plot_counts_input <- data.frame(counts_input[, 4:ncol(counts_input)])
colnames(plot_counts_input) <- colnames(plot_counts_input) %>% str_replace("X.", "") %>% str_remove("\\.$")
meta_input <- data.frame(row.names = colnames(plot_counts_input),
                         genotype = colnames(plot_counts_input) %>% str_remove("\\_.*"),
                         sample = ifelse(grepl("i", colnames(plot_counts_input)), "input", "ChIPseq"))
cat(sprintf("bins %d samples %d\n", nrow(plot_counts_input), ncol(plot_counts_input)))
cat(sprintf("%s %.0f reads\n", colnames(plot_counts_input), colSums(plot_counts_input)), sep = "")

# Draw the samples on the principal components.
dds_input <- suppressMessages(DESeqDataSetFromMatrix(plot_counts_input, meta_input, design = ~sample + genotype))
vst_input <- vst(dds_input)
vst_input_counts <- assay(vst_input)
pc_input <- prcomp(t(vst_input_counts))
share <- summary(pc_input)$importance[2, ] * 100
cat(sprintf("PC1 %.1f%% PC2 %.1f%% PC3 %.1f%%\n", share[1], share[2], share[3]))
# The sign of a component means nothing: turn each so that cKO_1 is positive.
turned <- sweep(pc_input$x, 2, ifelse(pc_input$x[1, ] < 0, -1, 1), "*")
plot_pca_input <- data.frame(turned, meta_input)
with(plot_pca_input, cat(sprintf("%s %.2f %.2f %.2f\n", rownames(plot_pca_input), PC1, PC2, PC3), sep = ""))
svg("pca.svg", 7, 5)
# The key writes its shares into the labels by hand, 84% and 3%; these are worked out.
print(ggplot(plot_pca_input, aes(PC1, PC2, color = genotype, shape = sample, label = rownames(plot_pca_input)), size = 3) +
  theme_bw() + geom_point() + geom_text_repel() +
  xlab(sprintf("PC1 (%.0f%% of variance)", share[1])) + ylab(sprintf("PC2 (%.0f%% of variance)", share[2])) +
  scale_x_continuous(expand = c(0.3, 0.3)) +
  theme(plot.title = element_text(size = rel(1.5)), axis.title = element_text(size = rel(1.5)), axis.text = element_text(size = rel(1.25))))
invisible(dev.off())

# Find out why one sample lies apart.
chrom <- counts_input[[1]]
over <- function(which, middle) sapply(plot_counts_input, function(n) middle(n[chrom == which]) / middle(n[grepl("^chr[0-9]+$", chrom)]))
sex <- data.frame(sample = colnames(plot_counts_input), x = over("chrX", median), y = over("chrY", mean))
with(sex, cat(sprintf("%s: X %.2f, Y %.3f\n", sample, x, y), sep = ""))

# Draw how alike every pair of samples is.
alike <- cor(vst_input_counts)
annotation <- meta_input
heat.colors <- brewer.pal(6, "YlOrRd")
svg("heatmap.svg", 7, 6)
pheatmap(alike, color = heat.colors, annotation = annotation)
invisible(dev.off())
kind <- meta_input$sample
group <- outer(kind, kind, function(a, b) ifelse(a == b, a, "one of each"))
for (g in c("ChIPseq", "input", "one of each")) {
  r <- alike[upper.tri(alike) & group == g]
  cat(sprintf("%s: %d pairs, %.3f to %.3f\n", g, length(r), min(r), max(r)))
}

# Merge the peaks of the cKO replicates.
sample_files <- list.files(path = "./data", pattern = "^cKO_.*narrowPeak", full.names = T)
vars <- basename(sample_files) %>% str_remove("_peaks.narrowPeak")
for (r in 1:length(sample_files)) assign(vars[r], suppressWarnings(ChIPpeakAnno::toGRanges(sample_files[r], format = "narrowPeak", header = FALSE)))
olaps_cko <- suppressWarnings(findOverlapsOfPeaks(cKO_H3K27ac_ChIPseq_REP1, cKO_H3K27ac_ChIPseq_REP2,
                                                  cKO_H3K27ac_ChIPseq_REP3, connectedPeaks = "merge"))
set_counts <- olaps_cko$venn_cnt[, colnames(olaps_cko$venn_cnt)] %>%
  as.data.frame() %>%
  mutate(group_number = row_number()) %>%
  pivot_longer(!Counts & !group_number, names_to = "sample", values_to = "member") %>%
  filter(member > 0) %>%
  group_by(Counts, group_number) %>%
  summarize(group = paste(sample, collapse = "&"), .groups = "drop")
counts <- data.frame(group = str_remove_all(set_counts$group, "cKO_H3K27ac_ChIPseq_"), count = set_counts$Counts) %>% arrange(desc(count))
cat(sprintf("regions %d\n", sum(counts$count)))
cat(sprintf("%s %d\n", counts$group, counts$count), sep = "")

# Draw the overlaps.
svg("venn.svg", 7, 7)
venstats <- makeVennDiagram(olaps_cko, connectedPeaks = "merge",
                            fill    = c("#CC79A7", "#56B4E9", "#F0E442"), # circle fill color
                            col     = c("#D55E00", "#0072B2", "#E69F00"), # circle border color
                            cat.col = c("#D55E00", "#0072B2", "#E69F00")) # category name color
invisible(dev.off())
set_counts_upset <- set_counts$Counts
names(set_counts_upset) <- set_counts$group
svg("upset.svg", 7, 5)
print(upset(fromExpression(set_counts_upset), order.by = "freq", text.scale = 1.5))
invisible(dev.off())

# Look at the peaks that only one replicate has.
three <- list(REP1 = cKO_H3K27ac_ChIPseq_REP1, REP2 = cKO_H3K27ac_ChIPseq_REP2, REP3 = cKO_H3K27ac_ChIPseq_REP3)
alone <- bind_rows(lapply(names(three), function(n) {
  own <- three[[n]]
  others <- three[names(three) != n]
  lonely <- !overlapsAny(own, others[[1]]) & !overlapsAny(own, others[[2]])
  data.frame(replicate = n, peaks = length(own), alone = sum(lonely), median_all = median(own$signalValue), median_alone = median(own$signalValue[lonely]))
}))
with(alone, cat(sprintf("%s: %d of %d peaks alone, median enrichment %.2f against %.2f\n", replicate, alone, peaks, median_alone, median_all), sep = ""))

# Save the results.
save_csv <- function(t, file) write.csv(t, file, row.names = FALSE)
save_csv(with(plot_pca_input, data.frame(sample = rownames(plot_pca_input), genotype, kind = sample, PC1, PC2, PC3)), "pca.csv")
save_csv(data.frame(sample = rownames(alike), alike, check.names = FALSE), "correlation.csv")
save_csv(sex, "sex.csv")
save_csv(counts, "counts.csv")
save_csv(alone, "alone.csv")
cat("saved pca.csv correlation.csv sex.csv counts.csv alone.csv\n")
