# The plots tutorial with ggplot2: the expected output.
# https://biolang.dev/docs/tutorials/visualization.html
library(ggplot2)

# Step 1: read the results for every gene
results <- read.csv("data/steroid_results.csv")
cat(sprintf("genes %d\n", nrow(results)))

# Step 2: draw a histogram of the changes
cat(sprintf("less than doubled or halved %d\n", sum(abs(results$log2fc) < 1)))
picture <- ggplot(results, aes(log2fc)) +
  geom_histogram(breaks = seq(min(results$log2fc), max(results$log2fc), length.out = 21)) +
  labs(title = "Most genes hardly change")
ggsave("out/bioconductor-histogram.png", picture, width = 8, height = 6)

# Step 3: draw a volcano plot
certain <- results$padj < 0.05
results$kind <- ifelse(certain & results$log2fc >= 1, "up", ifelse(certain & results$log2fc <= -1, "down", "other"))
cat(sprintf("up %d, down %d\n", sum(results$kind == "up"), sum(results$kind == "down")))
picture <- ggplot(results, aes(log2fc, -log10(padj), colour = kind)) +
  geom_point(size = 0.8) +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.2) +
  geom_vline(xintercept = c(-1, 1), linewidth = 0.2) +
  scale_colour_manual(values = c(up = "firebrick", down = "steelblue", other = "grey60")) +
  labs(title = "With the steroid, against without")
ggsave("out/bioconductor-volcano.png", picture, width = 8, height = 6)

# Step 4: draw a heatmap of the top genes
levels <- read.csv("data/steroid_levels.csv", row.names = "gene")
scores <- t(scale(t(levels)))
cat(rownames(scores)[1], sprintf("%.2f", scores[1, ]))
cat("\n")
long <- as.data.frame(as.table(scores))
long$Var1 <- factor(long$Var1, rev(rownames(scores))) # the first gene at the top
picture <- ggplot(long, aes(Var2, Var1, fill = Freq)) +
  geom_tile() +
  scale_fill_viridis_c() +
  labs(title = "The top 20 genes", x = NULL, y = NULL)
ggsave("out/bioconductor-heatmap.png", picture, width = 8, height = 6)

# Step 5: look at one gene
one <- data.frame(group = factor(sub("_.*", "", names(levels)), levels = c("untreated", "treated")),
                  level = unlist(levels["PER1", ]))
for (group in c("untreated", "treated")) {
  cat(sprintf("PER1 %s: median %.2f\n", group, median(one$level[one$group == group])))
}
picture <- ggplot(one, aes(group, level)) +
  geom_boxplot() +
  geom_point() +
  labs(title = "PER1")
ggsave("out/bioconductor-boxplot.png", picture, width = 8, height = 6)
