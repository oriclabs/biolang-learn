# Data visualisation: the RNA-seq table of mouse genes drawn layer by layer, as the course's
# ggplot2 episode draws it: histograms, scatter plots of fold changes, boxplots and violins
# by sample, lines over time in panels, themes and colours, and plots put side by side.
# Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
# influenza infection (Blackmore and others, 2017). One row per gene and sample.
library(biolang)
words <- function(x) paste(x, collapse = " ")
plot_it <- function(t, options) bl$layered_plot(t, options)
# A plot of every sample's genes (32,000 points) is saved as PNG, the others as SVG.
save <- function(t, options, file) invisible((if (endsWith(file, ".png")) bl$save_png else bl$save_svg)(plot_it(t, modifyList(list(width = 504L, height = 504L), options)), file))
grid <- function(plots, options, file) invisible(bl$save_svg(bl$plot_grid(plots, c(list(panel_labels = as.list(rep("", length(plots)))), options)), file))
# Means of groups, sorted as text byte by byte, as BioLang's group_by() sorts its keys.
group_means <- function(t, cols, value) {
  out <- aggregate(t[[value]], by = t[cols], FUN = mean)
  names(out)[ncol(out)] <- "mean_exp"
  out[order(do.call(paste, out[cols]), method = "radix"), ]
}
layer <- function(...) list(list(...))

# Read the table.
# BioLang reads the CSV file and draws; base R reshapes.
rna <- bl$read_csv("data/rnaseq.csv")
cat(sprintf("rna %d rows\n", nrow(rna)))

# Draw histograms.
expression <- list(x = "expression")
save(rna, c(expression, list(layers = layer(geom = "histogram"))), "hist.svg")
save(rna, c(expression, list(layers = layer(geom = "histogram", bins = 15L))), "hist_bins15.svg")
save(rna, c(expression, list(layers = layer(geom = "histogram", binwidth = 2000L))), "hist_binwidth2000.svg")
cat(sprintf("expression from %d to %d\n", min(rna$expression), max(rna$expression)))

# Transform the expression.
rna$expression_log <- log2(rna$expression + 1)
save(rna, list(x = "expression_log", layers = layer(geom = "histogram")), "hist_log.svg")
save(rna, c(expression, list(x_scale = "log10", layers = layer(geom = "histogram"))), "hist_log10.svg")
cat(sprintf("zero counts %d\n", sum(rna$expression == 0)))

# Compare fold changes in a scatter plot.
means <- group_means(rna, c("gene", "time"), "expression_log")
rna_fc <- data.frame(gene = unique(means$gene))
rna_fc$gene_biotype <- rna$gene_biotype[match(rna_fc$gene, rna$gene)]
for (day in c(0, 4, 8)) {
  part <- means[means$time == day, ]
  rna_fc[[paste0("t", day)]] <- part$mean_exp[match(rna_fc$gene, part$gene)]
}
rna_fc$time_8_vs_0 <- rna_fc$t8 - rna_fc$t0
rna_fc$time_4_vs_0 <- rna_fc$t4 - rna_fc$t0
cat(sprintf("rna_fc %d genes\n", nrow(rna_fc)))
fc <- list(x = "time_4_vs_0", y = "time_8_vs_0")
save(rna_fc, c(fc, list(layers = layer(geom = "point"))), "fc.svg")
save(rna_fc, c(fc, list(layers = layer(geom = "point", alpha = 0.3))), "fc_alpha.svg")
save(rna_fc, c(fc, list(layers = layer(geom = "point", alpha = 0.3, color = "blue"))), "fc_blue.svg")
by_type <- c(fc, list(color_by = "gene_biotype"))
save(rna_fc, c(by_type, list(layers = layer(geom = "point", alpha = 0.3))), "fc_biotype.svg")
save(rna_fc, c(by_type, list(layers = layer(geom = "point", alpha = 0.3))), "fc_biotype_plot.svg")
diagonal <- list(geom = "abline", intercept = 0L)
save(rna_fc, c(by_type, list(layers = list(list(geom = "point", alpha = 0.3), diagonal))), "fc_diagonal.svg")
save(rna_fc, c(by_type, list(layers = list(list(geom = "jitter", alpha = 0.3), diagonal))), "fc_jitter.svg")
save(rna_fc, c(fc, list(layers = list(list(geom = "hex"), diagonal))), "fc_hex.svg")
cat(sprintf("%d genes rose more by day 8 than by day 4\n", sum(rna_fc$time_8_vs_0 > rna_fc$time_4_vs_0)))

# Compare the samples.
by_sample <- list(x = "sample", y = "expression_log")
turned <- list(x_tick_angle = 90L, x_tick_hjust = 0.5, x_tick_vjust = 0.5)
points <- list(geom = "jitter", alpha = 0.2, color = "tomato")
boxes <- list(geom = "boxplot", fill = "none")
save(rna, c(by_sample, list(color_by = "time", layers = layer(geom = "point"))), "samples_points.png")
save(rna, c(by_sample, list(layers = layer(geom = "boxplot"))), "samples_boxplot.svg")
save(rna, c(by_sample, list(layers = list(points, boxes))), "samples_jitter_boxplot.png")
save(rna, c(by_sample, list(layers = list(boxes, points))), "samples_boxplot_jitter.png")
save(rna, c(by_sample, turned, list(layers = list(points, boxes))), "samples_turned.png")
save(rna, c(by_sample, turned, list(color_by = "time", layers = list(list(geom = "jitter", alpha = 0.2), boxes))), "samples_time_number.png")
rna$day <- as.character(rna$time)
save(rna, c(by_sample, turned, list(color_by = "day", legend_title = "as.factor(time)", layers = list(list(geom = "jitter", alpha = 0.2), boxes))), "samples_time_factor.png")
save(rna, c(by_sample, turned, list(fill_by = "day", legend_title = "as.factor(time)", layers = layer(geom = "violin"))), "violin_time.png")
save(rna, c(by_sample, turned, list(fill_by = "sex", layers = layer(geom = "violin"))), "violin_sex.png")
medians <- aggregate(expression_log ~ sample, data = rna, FUN = median)
names(medians)[2] <- "median"
medians <- medians[order(-medians$median), ]
cat(sprintf("highest median %s %.2f, lowest %s %.2f\n", medians$sample[1], medians$median[1], medians$sample[22], medians$median[22]))

# Draw lines over time.
genes_selected <- rna_fc$gene[order(-rna_fc$time_8_vs_0)][1:10]
cat(sprintf("rose most %s\n", words(genes_selected)))
sub_rna <- rna[rna$gene %in% genes_selected, ]
mean_exp_by_time <- group_means(sub_rna, c("gene", "time"), "expression_log")
cat(sprintf("mean_exp_by_time %d rows\n", nrow(mean_exp_by_time)))
over_time <- list(x = "time", y = "mean_exp")
save(mean_exp_by_time, c(over_time, list(layers = layer(geom = "line"))), "lines_one.svg")
save(mean_exp_by_time, c(over_time, list(group = "gene", layers = layer(geom = "line"))), "lines_genes.svg")
save(mean_exp_by_time, c(over_time, list(color_by = "gene", layers = layer(geom = "line"))), "lines_colours.svg")

# Split into panels.
lines <- c(over_time, list(layers = layer(geom = "line"), facet_by = "gene", facet_layout = "wrap"))
save(mean_exp_by_time, lines, "facet_genes.svg")
save(mean_exp_by_time, c(lines, list(facet_scales = "free_y")), "facet_free_y.svg")
mean_exp_by_time_sex <- group_means(sub_rna, c("gene", "time", "sex"), "expression_log")
cat(sprintf("mean_exp_by_time_sex %d rows\n", nrow(mean_exp_by_time_sex)))
by_sex <- c(lines, list(color_by = "sex", facet_scales = "free_y"))
save(mean_exp_by_time_sex, by_sex, "facet_sex.svg")
plain <- c(by_sex, list(theme = "bw", vertical_grid = FALSE, horizontal_grid = FALSE))
save(mean_exp_by_time_sex, plain, "facet_sex_white.svg")
mean_exp_by_chromosome <- group_means(rna, c("chromosome_name", "time"), "expression_log")
save(mean_exp_by_chromosome, c(over_time, list(layers = layer(geom = "line"), facet_by = "chromosome_name", facet_layout = "wrap",
  facet_scales = "free_y", width = 700L, height = 700L)), "facet_chromosomes.svg")
cat(sprintf("chromosomes %d\n", length(unique(mean_exp_by_chromosome$chromosome_name))))
genes_by_sex <- c(over_time, list(color_by = "gene", layers = layer(geom = "line"), facet_by = "sex"))
save(mean_exp_by_time_sex, c(genes_by_sex, list(facet_layout = "rows")), "facet_sex_rows.svg")
save(mean_exp_by_time_sex, c(genes_by_sex, list(facet_layout = "columns")), "facet_sex_columns.svg")

# Name the axes and set the text.
labels <- list(title = "Mean gene expression by duration of the infection", xlabel = "Duration of the infection (in days)", ylabel = "Mean gene expression")
wide <- list(width = 700L, height = 500L)
save(mean_exp_by_time_sex, c(plain, labels, wide), "labels.svg")
save(mean_exp_by_time_sex, c(plain, labels, list(base_size = 16L), wide), "labels_large.svg")
blue_theme <- list(base_size = 16L, tick_size = 12L, tick_color = "royalblue4", grid_color = "lightsteelblue1")
save(mean_exp_by_time_sex, c(by_sex, list(theme = "bw"), labels, blue_theme, list(legend_position = "top"), wide), "labels_blue.svg")
save(rna, c(list(x = "expression_log"), blue_theme, list(layers = layer(geom = "histogram", bins = 20L))), "hist_blue.svg")

# Change the lines and colours.
save(mean_exp_by_time_sex, plain, "facet_sex_plain.svg")
save(mean_exp_by_time_sex, modifyList(plain, list(layers = layer(geom = "line", linewidth = 1.5))), "facet_sex_thick.svg")
renamed <- c(plain, list(legend_title = "Gender", legend_labels = list("F", "M")))
save(mean_exp_by_time_sex, renamed, "facet_sex_renamed.svg")
save(mean_exp_by_time_sex, c(renamed, list(palette = list("#1B9E77", "#D95F02"))), "facet_sex_dark2.svg")
save(mean_exp_by_time_sex, c(renamed, list(palette = list("royalblue", "deeppink"))), "facet_sex_manual.svg")

# Put plots together.
chromosomes <- c(as.character(1:19), "X", "Y")
gene_chromosome <- unique(rna[, c("chromosome_name", "gene")])
counted <- table(gene_chromosome$chromosome_name)
cat(sprintf("genes per chromosome: %s\n", paste(chromosomes, as.integer(counted[chromosomes]), collapse = ", ")))
chromosome_bars <- list(x = "chromosome_name", x_levels = as.list(chromosomes), y_scale = "log10",
  xlabel = "chromosome", ylabel = "log10(n genes)", layers = layer(geom = "bar", fill = "seagreen"))
sex_boxes <- list(x = "day", y = "expression_log", color_by = "sex", legend = FALSE,
  xlabel = "time", ylabel = "Mean gene exp", layers = layer(geom = "boxplot", fill = "none"))
count_gene_chromosome <- plot_it(gene_chromosome, c(chromosome_bars, list(format = "spec")))
exp_boxplot_sex <- plot_it(rna, c(sex_boxes, list(format = "spec")))
save(gene_chromosome, chromosome_bars, "genes_per_chromosome.svg")
save(rna, sex_boxes, "boxplot_sex.svg")
# Panels carry no letters, as patchwork draws them by default.
both <- list(count_gene_chromosome, exp_boxplot_sex)
grid(both, list(columns = 2L, panel_width = 252L, panel_height = 504L), "side_by_side.svg")
grid(both, list(columns = 1L, panel_width = 504L, panel_height = 252L), "stacked.svg")
grid(both, list(columns = 1L, panel_width = 504L, panel_height = 252L), "stacked_ncol.svg")
four <- list(count_gene_chromosome, count_gene_chromosome, exp_boxplot_sex, exp_boxplot_sex)
grid(four, list(layout = list("AA", "BC", "DD"), panel_width = 252L, panel_height = 168L), "four.svg")
grid(four, list(layout = list("AA", "BC", "DD"), panel_width = 252L, panel_height = 168L), "four_nested.svg")
grid(both, list(columns = 2L, panel_width = 360L, panel_height = 504L), "grid_arrange.svg")

# Draw with base graphics.
twenty <- data.frame(index = 1:20, value = 1:20)
base <- list(x = "index", y = "value", theme = "base", xlabel = "Index", ylabel = "1:20")
dots <- list(geom = "point", shape = "circle open")
red_line <- list(geom = "hline", yintercept = 10L, color = "red")
rectangle <- list(geom = "line", group = "side", linewidth = 3L, data = data.frame(
  side = c("bottom", "bottom", "right", "right", "top", "top", "left", "left"),
  index = c(5L, 15L, 15L, 15L, 5L, 15L, 5L, 5L), value = c(5L, 5L, 5L, 15L, 15L, 15L, 5L, 15L)))
painted <- list(
  plot_it(twenty, c(base, list(title = "First layer, produced with plot(1:20)", layers = list(dots), format = "spec"))),
  plot_it(twenty, c(base, list(title = "A horizontal red line, added with abline(h = 10)", layers = list(dots, red_line), format = "spec"))),
  plot_it(twenty, c(base, list(title = "A rectangle, added with rect(5, 5, 15, 15)", layers = list(dots, red_line, rectangle), format = "spec"))))
grid(painted, list(columns = 3L, panel_width = 288L, panel_height = 288L), "painter.svg")
# Random numbers come from BioLang's generator, so every language draws the same.
invisible(bl$set_seed(1L))
draws <- unlist(bl$rnorm(100L))
one <- data.frame(group = rep("1", 100), value = draws)
ten <- data.frame(column = paste0("V", (0:99) %/% 10 + 1), value = draws)
base_methods <- list(
  plot_it(one, list(x = "group", y = "value", theme = "base", title = "Boxplot of rnorm(100)", xlabel = "", ylabel = "", layers = layer(geom = "boxplot"), format = "spec")),
  plot_it(ten, list(x = "column", x_levels = as.list(paste0("V", 1:10)), y = "value", theme = "base", title = "Boxplot of matrix(rnorm(100), ncol = 10)", xlabel = "", ylabel = "", layers = layer(geom = "boxplot"), format = "spec")),
  plot_it(one, list(x = "value", theme = "base", title = "Histogram of rnorm(100)", xlabel = "rnorm(100)", ylabel = "Frequency", layers = layer(geom = "histogram", breaks = "Sturges"), format = "spec")),
  plot_it(ten, list(x = "value", theme = "base", title = "Histogram of matrix(rnorm(100), ncol = 10)", xlabel = "matrix(rnorm(100), ncol = 10)", ylabel = "Frequency", layers = layer(geom = "histogram", breaks = "Sturges"), format = "spec")))
grid(base_methods, list(columns = 2L, panel_width = 288L, panel_height = 288L), "base_methods.svg")
cat(sprintf("100 draws: mean %.3f, sd %.3f\n", mean(draws), sd(draws)))

# Save the summaries.
write.csv(rna_fc[, c("gene", "gene_biotype", "t0", "t4", "t8", "time_8_vs_0", "time_4_vs_0")], "rna_fc.csv", row.names = FALSE)
write.csv(medians, "sample_medians.csv", row.names = FALSE)
cat("saved rna_fc.csv sample_medians.csv and 51 figures\n")
