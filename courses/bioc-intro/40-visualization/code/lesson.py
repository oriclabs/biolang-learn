"""Data visualisation: the RNA-seq table of mouse genes drawn layer by layer, as the course's
ggplot2 episode draws it: histograms, scatter plots of fold changes, boxplots and violins
by sample, lines over time in panels, themes and colours, and plots put side by side.

Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
influenza infection (Blackmore and others, 2017). One row per gene and sample.
"""
import statistics

import biolang as bl
import numpy as np
import pandas as pd


def plot(t, options):
    return bl.layered_plot(t, options)


def save(t, options, file):
    # A plot of every sample's genes (32,000 points) is saved as PNG, the others as SVG.
    (bl.save_png if file.endswith(".png") else bl.save_svg)(plot(t, {"width": 504, "height": 504, **options}), file)


def wider(t, names_from, values_from, index):
    w = t.pivot(index=index, columns=names_from, values=values_from)
    w = w.reindex(index=t[index].unique(), columns=t[names_from].unique())
    w.columns.name = None
    return w.reset_index()


# Read the table.
# BioLang reads the CSV file and draws; pandas reshapes.
rna = bl.read_csv("data/rnaseq.csv").to_pandas()
print(f"rna {len(rna)} rows")

# Draw histograms.
expression = {"x": "expression"}
save(rna, {**expression, "layers": [{"geom": "histogram"}]}, "hist.svg")
save(rna, {**expression, "layers": [{"geom": "histogram", "bins": 15}]}, "hist_bins15.svg")
save(rna, {**expression, "layers": [{"geom": "histogram", "binwidth": 2000}]}, "hist_binwidth2000.svg")
print(f"expression from {rna['expression'].min()} to {rna['expression'].max()}")

# Transform the expression.
rna["expression_log"] = np.log2(rna["expression"] + 1)
save(rna, {"x": "expression_log", "layers": [{"geom": "histogram"}]}, "hist_log.svg")
save(rna, {**expression, "x_scale": "log10", "layers": [{"geom": "histogram"}]}, "hist_log10.svg")
print(f"zero counts {(rna['expression'] == 0).sum()}")

# Compare fold changes in a scatter plot.
means = rna.groupby(["gene", "time"])["expression_log"].mean().reset_index(name="mean_exp")
means["time"] = "t" + means["time"].astype(str)
rna_fc = wider(means, "time", "mean_exp", "gene")
rna_fc.insert(1, "gene_biotype", rna_fc["gene"].map(rna.drop_duplicates("gene").set_index("gene")["gene_biotype"]))
rna_fc["time_8_vs_0"] = rna_fc["t8"] - rna_fc["t0"]
rna_fc["time_4_vs_0"] = rna_fc["t4"] - rna_fc["t0"]
print(f"rna_fc {len(rna_fc)} genes")
fc = {"x": "time_4_vs_0", "y": "time_8_vs_0"}
save(rna_fc, {**fc, "layers": [{"geom": "point"}]}, "fc.svg")
save(rna_fc, {**fc, "layers": [{"geom": "point", "alpha": 0.3}]}, "fc_alpha.svg")
save(rna_fc, {**fc, "layers": [{"geom": "point", "alpha": 0.3, "color": "blue"}]}, "fc_blue.svg")
by_type = {**fc, "color_by": "gene_biotype"}
save(rna_fc, {**by_type, "layers": [{"geom": "point", "alpha": 0.3}]}, "fc_biotype.svg")
save(rna_fc, {**by_type, "layers": [{"geom": "point", "alpha": 0.3}]}, "fc_biotype_plot.svg")
save(rna_fc, {**by_type, "layers": [{"geom": "point", "alpha": 0.3}, {"geom": "abline", "intercept": 0}]}, "fc_diagonal.svg")
save(rna_fc, {**by_type, "layers": [{"geom": "jitter", "alpha": 0.3}, {"geom": "abline", "intercept": 0}]}, "fc_jitter.svg")
save(rna_fc, {**fc, "layers": [{"geom": "hex"}, {"geom": "abline", "intercept": 0}]}, "fc_hex.svg")
print(f"{(rna_fc['time_8_vs_0'] > rna_fc['time_4_vs_0']).sum()} genes rose more by day 8 than by day 4")

# Compare the samples.
by_sample = {"x": "sample", "y": "expression_log"}
turned = {"x_tick_angle": 90, "x_tick_hjust": 0.5, "x_tick_vjust": 0.5}
save(rna, {**by_sample, "color_by": "time", "layers": [{"geom": "point"}]}, "samples_points.png")
save(rna, {**by_sample, "layers": [{"geom": "boxplot"}]}, "samples_boxplot.svg")
points = {"geom": "jitter", "alpha": 0.2, "color": "tomato"}
boxes = {"geom": "boxplot", "fill": "none"}
save(rna, {**by_sample, "layers": [points, boxes]}, "samples_jitter_boxplot.png")
save(rna, {**by_sample, "layers": [boxes, points]}, "samples_boxplot_jitter.png")
save(rna, {**by_sample, **turned, "layers": [points, boxes]}, "samples_turned.png")
save(rna, {**by_sample, **turned, "color_by": "time", "layers": [{"geom": "jitter", "alpha": 0.2}, boxes]}, "samples_time_number.png")
rna["day"] = rna["time"].astype(str)
save(rna, {**by_sample, **turned, "color_by": "day", "legend_title": "as.factor(time)", "layers": [{"geom": "jitter", "alpha": 0.2}, boxes]}, "samples_time_factor.png")
save(rna, {**by_sample, **turned, "fill_by": "day", "legend_title": "as.factor(time)", "layers": [{"geom": "violin"}]}, "violin_time.png")
save(rna, {**by_sample, **turned, "fill_by": "sex", "layers": [{"geom": "violin"}]}, "violin_sex.png")
medians = (rna.groupby("sample")["expression_log"].median().reset_index(name="median")
           .sort_values("median", ascending=False, kind="stable").reset_index(drop=True))
print(f"highest median {medians['sample'][0]} {medians['median'][0]:.2f}, lowest {medians['sample'][21]} {medians['median'][21]:.2f}")

# Draw lines over time.
genes_selected = list(rna_fc.sort_values("time_8_vs_0", ascending=False, kind="stable")["gene"].head(10))
print(f"rose most {' '.join(genes_selected)}")
sub_rna = rna[rna["gene"].isin(genes_selected)]
mean_exp_by_time = sub_rna.groupby(["gene", "time"])["expression_log"].mean().reset_index(name="mean_exp")
print(f"mean_exp_by_time {len(mean_exp_by_time)} rows")
over_time = {"x": "time", "y": "mean_exp"}
save(mean_exp_by_time, {**over_time, "layers": [{"geom": "line"}]}, "lines_one.svg")
save(mean_exp_by_time, {**over_time, "group": "gene", "layers": [{"geom": "line"}]}, "lines_genes.svg")
save(mean_exp_by_time, {**over_time, "color_by": "gene", "layers": [{"geom": "line"}]}, "lines_colours.svg")

# Split into panels.
lines = {**over_time, "layers": [{"geom": "line"}], "facet_by": "gene", "facet_layout": "wrap"}
save(mean_exp_by_time, lines, "facet_genes.svg")
save(mean_exp_by_time, {**lines, "facet_scales": "free_y"}, "facet_free_y.svg")
mean_exp_by_time_sex = sub_rna.groupby(["gene", "time", "sex"])["expression_log"].mean().reset_index(name="mean_exp")
print(f"mean_exp_by_time_sex {len(mean_exp_by_time_sex)} rows")
by_sex = {**lines, "color_by": "sex", "facet_scales": "free_y"}
save(mean_exp_by_time_sex, by_sex, "facet_sex.svg")
plain = {**by_sex, "theme": "bw", "vertical_grid": False, "horizontal_grid": False}
save(mean_exp_by_time_sex, plain, "facet_sex_white.svg")
mean_exp_by_chromosome = rna.groupby(["chromosome_name", "time"])["expression_log"].mean().reset_index(name="mean_exp")
save(mean_exp_by_chromosome, {**over_time, "layers": [{"geom": "line"}], "facet_by": "chromosome_name", "facet_layout": "wrap",
                              "facet_scales": "free_y", "width": 700, "height": 700}, "facet_chromosomes.svg")
print(f"chromosomes {mean_exp_by_chromosome['chromosome_name'].nunique()}")
genes_by_sex = {**over_time, "color_by": "gene", "layers": [{"geom": "line"}], "facet_by": "sex"}
save(mean_exp_by_time_sex, {**genes_by_sex, "facet_layout": "rows"}, "facet_sex_rows.svg")
save(mean_exp_by_time_sex, {**genes_by_sex, "facet_layout": "columns"}, "facet_sex_columns.svg")

# Name the axes and set the text.
labels = {"title": "Mean gene expression by duration of the infection", "xlabel": "Duration of the infection (in days)", "ylabel": "Mean gene expression"}
save(mean_exp_by_time_sex, {**plain, **labels, "width": 700, "height": 500}, "labels.svg")
save(mean_exp_by_time_sex, {**plain, **labels, "base_size": 16, "width": 700, "height": 500}, "labels_large.svg")
blue_theme = {"base_size": 16, "tick_size": 12, "tick_color": "royalblue4", "grid_color": "lightsteelblue1"}
save(mean_exp_by_time_sex, {**by_sex, "theme": "bw", **labels, **blue_theme, "legend_position": "top", "width": 700, "height": 500}, "labels_blue.svg")
save(rna, {"x": "expression_log", **blue_theme, "layers": [{"geom": "histogram", "bins": 20}]}, "hist_blue.svg")

# Change the lines and colours.
save(mean_exp_by_time_sex, plain, "facet_sex_plain.svg")
save(mean_exp_by_time_sex, {**plain, "layers": [{"geom": "line", "linewidth": 1.5}]}, "facet_sex_thick.svg")
renamed = {**plain, "legend_title": "Gender", "legend_labels": ["F", "M"]}
save(mean_exp_by_time_sex, renamed, "facet_sex_renamed.svg")
save(mean_exp_by_time_sex, {**renamed, "palette": ["#1B9E77", "#D95F02"]}, "facet_sex_dark2.svg")
save(mean_exp_by_time_sex, {**renamed, "palette": ["royalblue", "deeppink"]}, "facet_sex_manual.svg")

# Put plots together.
chromosomes = [str(i) for i in range(1, 20)] + ["X", "Y"]
gene_chromosome = rna[["chromosome_name", "gene"]].drop_duplicates()
counted = gene_chromosome["chromosome_name"].value_counts()
print(f"genes per chromosome: {', '.join(f'{c} {counted.get(c, 0)}' for c in chromosomes)}")
chromosome_bars = {"x": "chromosome_name", "x_levels": chromosomes, "y_scale": "log10",
                   "xlabel": "chromosome", "ylabel": "log10(n genes)", "layers": [{"geom": "bar", "fill": "seagreen"}]}
sex_boxes = {"x": "day", "y": "expression_log", "color_by": "sex", "legend": False,
             "xlabel": "time", "ylabel": "Mean gene exp", "layers": [{"geom": "boxplot", "fill": "none"}]}
count_gene_chromosome = plot(gene_chromosome, {**chromosome_bars, "format": "spec"})
exp_boxplot_sex = plot(rna, {**sex_boxes, "format": "spec"})
save(gene_chromosome, chromosome_bars, "genes_per_chromosome.svg")
save(rna, sex_boxes, "boxplot_sex.svg")
# Panels carry no letters, as patchwork draws them by default.
untagged = lambda plots: [""] * len(plots)
both = [count_gene_chromosome, exp_boxplot_sex]
bl.save_svg(bl.plot_grid(both, {"panel_labels": untagged(both), "columns": 2, "panel_width": 252, "panel_height": 504}), "side_by_side.svg")
bl.save_svg(bl.plot_grid(both, {"panel_labels": untagged(both), "columns": 1, "panel_width": 504, "panel_height": 252}), "stacked.svg")
bl.save_svg(bl.plot_grid(both, {"panel_labels": untagged(both), "columns": 1, "panel_width": 504, "panel_height": 252}), "stacked_ncol.svg")
four = [count_gene_chromosome, count_gene_chromosome, exp_boxplot_sex, exp_boxplot_sex]
bl.save_svg(bl.plot_grid(four, {"panel_labels": untagged(four), "layout": ["AA", "BC", "DD"], "panel_width": 252, "panel_height": 168}), "four.svg")
bl.save_svg(bl.plot_grid(four, {"panel_labels": untagged(four), "layout": ["AA", "BC", "DD"], "panel_width": 252, "panel_height": 168}), "four_nested.svg")
bl.save_svg(bl.plot_grid(both, {"panel_labels": untagged(both), "columns": 2, "panel_width": 360, "panel_height": 504}), "grid_arrange.svg")

# Draw with base graphics.
twenty = pd.DataFrame({"index": range(1, 21), "value": range(1, 21)})
base = {"x": "index", "y": "value", "theme": "base", "xlabel": "Index", "ylabel": "1:20"}
dots = {"geom": "point", "shape": "circle open"}
red_line = {"geom": "hline", "yintercept": 10, "color": "red"}
rectangle = {"geom": "line", "group": "side", "linewidth": 3, "data": pd.DataFrame({
    "side": ["bottom", "bottom", "right", "right", "top", "top", "left", "left"],
    "index": [5, 15, 15, 15, 5, 15, 5, 5], "value": [5, 5, 5, 15, 15, 15, 5, 15]})}
painted = [
    plot(twenty, {**base, "title": "First layer, produced with plot(1:20)", "layers": [dots], "format": "spec"}),
    plot(twenty, {**base, "title": "A horizontal red line, added with abline(h = 10)", "layers": [dots, red_line], "format": "spec"}),
    plot(twenty, {**base, "title": "A rectangle, added with rect(5, 5, 15, 15)", "layers": [dots, red_line, rectangle], "format": "spec"})]
bl.save_svg(bl.plot_grid(painted, {"panel_labels": untagged(painted), "columns": 3, "panel_width": 288, "panel_height": 288}), "painter.svg")
# Random numbers come from BioLang's generator, so every language draws the same.
bl.set_seed(1)
draws = list(bl.rnorm(100))
one = pd.DataFrame({"group": ["1"] * 100, "value": draws})
ten = pd.DataFrame({"column": [f"V{i // 10 + 1}" for i in range(100)], "value": draws})
base_methods = [
    plot(one, {"x": "group", "y": "value", "theme": "base", "title": "Boxplot of rnorm(100)", "xlabel": "", "ylabel": "", "layers": [{"geom": "boxplot"}], "format": "spec"}),
    plot(ten, {"x": "column", "x_levels": [f"V{i}" for i in range(1, 11)], "y": "value", "theme": "base", "title": "Boxplot of matrix(rnorm(100), ncol = 10)", "xlabel": "", "ylabel": "", "layers": [{"geom": "boxplot"}], "format": "spec"}),
    plot(one, {"x": "value", "theme": "base", "title": "Histogram of rnorm(100)", "xlabel": "rnorm(100)", "ylabel": "Frequency", "layers": [{"geom": "histogram", "breaks": "Sturges"}], "format": "spec"}),
    plot(ten, {"x": "value", "theme": "base", "title": "Histogram of matrix(rnorm(100), ncol = 10)", "xlabel": "matrix(rnorm(100), ncol = 10)", "ylabel": "Frequency", "layers": [{"geom": "histogram", "breaks": "Sturges"}], "format": "spec"})]
bl.save_svg(bl.plot_grid(base_methods, {"panel_labels": untagged(base_methods), "columns": 2, "panel_width": 288, "panel_height": 288}), "base_methods.svg")
print(f"100 draws: mean {statistics.mean(draws):.3f}, sd {statistics.stdev(draws):.3f}")

# Save the summaries.
rna_fc[["gene", "gene_biotype", "t0", "t4", "t8", "time_8_vs_0", "time_4_vs_0"]].to_csv("rna_fc.csv", index=False)
medians.to_csv("sample_medians.csv", index=False)
print("saved rna_fc.csv sample_medians.csv and 51 figures")
