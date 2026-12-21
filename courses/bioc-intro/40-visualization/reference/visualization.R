# The course's own code, episode "Data visualisation" (40-visualization.Rmd), chunk by chunk.
# Changes: the data is read from data/; every figure is saved as an SVG file with the name the
# other programs give it (7 by 7 inches, unless the chunk sets another size); the two summary
# tables are written. Chunks that install packages, show an error on purpose or are not run
# (eval=FALSE) are left out. The three tidyverse packages used are loaded by name.
for (p in c("dplyr", "tidyr", "ggplot2")) suppressPackageStartupMessages(library(p, character.only = TRUE))
options(dplyr.summarise.inform = FALSE)
save <- function(plot, file, width = 7, height = 7) {
  # A plot of every sample's genes (32,000 points) is saved as PNG, the others as SVG.
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 100) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# Read the table.
rna <- read.csv("data/rnaseq.csv")
# Draw histograms.
save(ggplot(data = rna, mapping = aes(x = expression)) +
  geom_histogram(), "hist.svg")
save(ggplot(rna, aes(x = expression)) +
    geom_histogram(bins = 15), "hist_bins15.svg")
save(ggplot(rna, aes(x = expression)) +
    geom_histogram(binwidth = 2000), "hist_binwidth2000.svg")
# Transform the expression.
rna <- rna |>
  mutate(expression_log = log2(expression + 1))
save(ggplot(rna, aes(x = expression_log)) + geom_histogram(), "hist_log.svg")
save(ggplot(data = rna,mapping = aes(x = expression))+
  geom_histogram() +
  scale_x_log10(), "hist_log10.svg")
# Compare fold changes in a scatter plot.
rna_fc <- rna |> select(gene, time,
                         gene_biotype, expression_log) |>
  group_by(gene, time, gene_biotype) |>
  summarize(mean_exp = mean(expression_log)) |>
  pivot_wider(names_from = time,
              values_from = mean_exp) |>
  mutate(time_8_vs_0 = `8` - `0`, time_4_vs_0 = `4` - `0`)
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0)) +
  geom_point(), "fc.svg")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0)) +
  geom_point(alpha = 0.3), "fc_alpha.svg")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0)) +
  geom_point(alpha = 0.3, color = "blue"), "fc_blue.svg")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0)) +
  geom_point(alpha = 0.3, aes(color = gene_biotype)), "fc_biotype.svg")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0,
                                color = gene_biotype)) +
  geom_point(alpha = 0.3), "fc_biotype_plot.svg")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0,
                                color = gene_biotype)) +
  geom_point(alpha = 0.3) +
  geom_abline(intercept = 0), "fc_diagonal.svg")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0,
                                color = gene_biotype)) +
  geom_jitter(alpha = 0.3) +
  geom_abline(intercept = 0), "fc_jitter.svg")
library("hexbin")
save(ggplot(data = rna_fc, mapping = aes(x = time_4_vs_0, y = time_8_vs_0)) +
  geom_hex() +
  geom_abline(intercept = 0), "fc_hex.svg")
# Compare the samples.
save(ggplot(data = rna, mapping = aes(y = expression_log, x = sample)) +
    geom_point(aes(color = time)), "samples_points.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log, x = sample)) +
  geom_boxplot(), "samples_boxplot.svg")
save(ggplot(data = rna,
         mapping = aes(y = expression_log, x = sample)) +
  geom_jitter(alpha = 0.2, color = "tomato") +
  geom_boxplot(alpha = 0), "samples_jitter_boxplot.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log, x = sample)) +
  geom_boxplot(alpha = 0) +
  geom_jitter(alpha = 0.2, color = "tomato"), "samples_boxplot_jitter.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log, x = sample)) +
  geom_jitter(alpha = 0.2, color = "tomato") +
  geom_boxplot(alpha = 0) +
  theme(axis.text.x = element_text(angle = 90,  hjust = 0.5, vjust = 0.5)), "samples_turned.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log,
                       x = sample)) +
  geom_jitter(alpha = 0.2, aes(color = time)) +
  geom_boxplot(alpha = 0) +
  theme(axis.text.x = element_text(angle = 90,  hjust = 0.5, vjust = 0.5)), "samples_time_number.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log,
                       x = sample)) +
  geom_jitter(alpha = 0.2, aes(color = as.factor(time))) +
  geom_boxplot(alpha = 0) +
  theme(axis.text.x = element_text(angle = 90,  hjust = 0.5, vjust = 0.5)), "samples_time_factor.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log, x = sample)) +
  geom_violin(aes(fill = as.factor(time))) +
  theme(axis.text.x = element_text(angle = 90,  hjust = 0.5, vjust = 0.5)), "violin_time.png")
save(ggplot(data = rna,
         mapping = aes(y = expression_log, x = sample)) +
  geom_violin(aes(fill = sex)) +
  theme(axis.text.x = element_text(angle = 90,  hjust = 0.5, vjust = 0.5)), "violin_sex.png")
medians <- rna |> group_by(sample) |> summarise(median = median(expression_log)) |> arrange(desc(median))
# Draw lines over time.
rna_fc <- rna_fc |> arrange(desc(time_8_vs_0))
genes_selected <- rna_fc$gene[1:10]
sub_rna <- rna |>
    filter(gene %in% genes_selected)
mean_exp_by_time <- sub_rna |>
  group_by(gene,time) |>
    summarize(mean_exp = mean(expression_log))
print(mean_exp_by_time)
save(ggplot(data = mean_exp_by_time, mapping = aes(x = time, y = mean_exp)) +
  geom_line(), "lines_one.svg")
save(ggplot(data = mean_exp_by_time,
       mapping = aes(x = time, y = mean_exp, group = gene)) +
  geom_line(), "lines_genes.svg")
save(ggplot(data = mean_exp_by_time,
       mapping = aes(x = time, y = mean_exp, color = gene)) +
  geom_line(), "lines_colours.svg")
# Split into panels.
save(ggplot(data = mean_exp_by_time,
       mapping = aes(x = time, y = mean_exp)) + geom_line() +
  facet_wrap(~ gene), "facet_genes.svg")
save(ggplot(data = mean_exp_by_time,
       mapping = aes(x = time, y = mean_exp)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y"), "facet_free_y.svg")
mean_exp_by_time_sex <- sub_rna |>
  group_by(gene, time, sex) |>
    summarize(mean_exp = mean(expression_log))
print(mean_exp_by_time_sex)
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y"), "facet_sex.svg")
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()), "facet_sex_white.svg")
mean_exp_by_chromosome <- rna |>
  group_by(chromosome_name, time) |>
  summarize(mean_exp = mean(expression_log))
save(ggplot(data = mean_exp_by_chromosome, mapping = aes(x = time,
                                y = mean_exp)) +
  geom_line() +
  facet_wrap(~ chromosome_name, scales = "free_y"), "facet_chromosomes.svg", 9.7, 9.7)
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = gene)) +
  geom_line() +
  facet_grid(sex ~ .), "facet_sex_rows.svg")
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = gene)) +
  geom_line() +
  facet_grid(. ~ sex), "facet_sex_columns.svg")
# Name the axes and set the text.
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(title = "Mean gene expression by duration of the infection",
       x = "Duration of the infection (in days)",
       y = "Mean gene expression"), "labels.svg", 9.7, 6.9)
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(title = "Mean gene expression by duration of the infection",
       x = "Duration of the infection (in days)",
       y = "Mean gene expression")  +
  theme(text = element_text(size = 16)), "labels_large.svg", 9.7, 6.9)
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(title = "Mean gene expression by duration of the infection",
       x = "Duration of the infection (in days)",
       y = "Mean gene expression")  +
  theme(text = element_text(size = 16),
        axis.text.x = element_text(colour = "royalblue4", size = 12),
        axis.text.y = element_text(colour = "royalblue4", size = 12),
        panel.grid = element_line(colour="lightsteelblue1"),
        legend.position = "top"), "labels_blue.svg", 9.7, 6.9)
blue_theme <- theme(axis.text.x = element_text(colour = "royalblue4",
                                               size = 12),
                    axis.text.y = element_text(colour = "royalblue4",
                                               size = 12),
                    text = element_text(size = 16),
                    panel.grid = element_line(colour="lightsteelblue1"))
save(ggplot(rna, aes(x = expression_log)) +
  geom_histogram(bins = 20) +
    blue_theme, "hist_blue.svg")
# Change the lines and colours.
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()), "facet_sex_plain.svg")
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line(linewidth = 1.5) +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()), "facet_sex_thick.svg")
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  scale_color_discrete(name = "Gender", labels = c("F", "M")), "facet_sex_renamed.svg")
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  scale_color_brewer(name = "Gender", labels = c("F", "M"), palette = "Dark2"), "facet_sex_dark2.svg")
save(ggplot(data = mean_exp_by_time_sex,
       mapping = aes(x = time, y = mean_exp, color = sex)) +
  geom_line() +
  facet_wrap(~ gene, scales = "free_y") +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  scale_color_manual(name = "Gender",  labels = c("F", "M"),
                     values = c("royalblue", "deeppink")), "facet_sex_manual.svg")
# Put plots together.
rna$chromosome_name <- factor(rna$chromosome_name,
                               levels = c(1:19,"X","Y"))
count_gene_chromosome <- rna |>
  select(chromosome_name, gene) |>
  distinct() |> ggplot() +
  geom_bar(aes(x = chromosome_name), fill = "seagreen",
           position = "dodge", stat = "count") +
  labs(y = "log10(n genes)", x = "chromosome") +
  scale_y_log10()
save(count_gene_chromosome, "genes_per_chromosome.svg")
exp_boxplot_sex <- ggplot(rna, aes(y=expression_log, x = as.factor(time),
                 color=sex)) +
   geom_boxplot(alpha = 0) +
  labs(y = "Mean gene exp",
       x = "time") + theme(legend.position = "none")
save(exp_boxplot_sex, "boxplot_sex.svg")
library("patchwork")
save(count_gene_chromosome + exp_boxplot_sex, "side_by_side.svg")
save(count_gene_chromosome / exp_boxplot_sex, "stacked.svg")
save(count_gene_chromosome + exp_boxplot_sex + plot_layout(ncol = 1), "stacked_ncol.svg")
save(count_gene_chromosome +
 (count_gene_chromosome + exp_boxplot_sex) +
 exp_boxplot_sex +
 plot_layout(ncol = 1), "four.svg")
save(count_gene_chromosome /
 (count_gene_chromosome | exp_boxplot_sex) /
 exp_boxplot_sex, "four_nested.svg")
library("gridExtra")
svg("grid_arrange.svg", width = 10, height = 7)
grid.arrange(count_gene_chromosome, exp_boxplot_sex, ncol = 2)
invisible(dev.off())
# Draw with base graphics.
svg("painter.svg", width = 12, height = 4)
par(mfrow = c(1, 3))
plot(1:20, main = "First layer, produced with plot(1:20)")
plot(1:20, main = "A horizontal red line, added with abline(h = 10)")
abline(h = 10, col = "red")
plot(1:20, main = "A rectangle, added with rect(5, 5, 15, 15)")
abline(h = 10, col = "red")
rect(5, 5, 15, 15, lwd = 3)
invisible(dev.off())
svg("base_methods.svg", width = 8, height = 8)
par(mfrow = c(2, 2))
boxplot(rnorm(100),
        main = "Boxplot of rnorm(100)")
boxplot(matrix(rnorm(100), ncol = 10),
        main = "Boxplot of matrix(rnorm(100), ncol = 10)")
hist(rnorm(100))
hist(matrix(rnorm(100), ncol = 10))
invisible(dev.off())
# Save the summaries.
write.csv(rna_fc |> select(gene, gene_biotype, t0 = `0`, t4 = `4`, t8 = `8`, time_8_vs_0, time_4_vs_0), "rna_fc.csv", row.names = FALSE)
write.csv(medians, "sample_medians.csv", row.names = FALSE)
