"""The course's episode "Data visualisation", step by step in pandas, numpy and matplotlib (no
BioLang): each ggplot2 figure drawn the nearest matplotlib way, saved under the same name.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

np.seterr(divide="ignore")
rng = np.random.default_rng(1)


def figure(file, draw, size=(7, 7), **kwargs):
    fig, ax = plt.subplots(figsize=size, **kwargs)
    draw(fig, ax)
    fig.tight_layout()
    fig.savefig(file)
    plt.close(fig)


def colours(levels, palette=None):
    palette = palette or plt.rcParams["axes.prop_cycle"].by_key()["color"]
    return {level: palette[i % len(palette)] for i, level in enumerate(levels)}


def jitter(values, width=0.4):
    return values + rng.uniform(-width, width, len(values))


# Read the table.
rna = pd.read_csv("data/rnaseq.csv")
# Draw histograms.
figure("hist.svg", lambda f, ax: ax.hist(rna["expression"], bins=30))
figure("hist_bins15.svg", lambda f, ax: ax.hist(rna["expression"], bins=15))
figure("hist_binwidth2000.svg", lambda f, ax: ax.hist(rna["expression"], bins=np.arange(-1000, rna["expression"].max() + 3000, 2000)))
# Transform the expression.
rna["expression_log"] = np.log2(rna["expression"] + 1)
figure("hist_log.svg", lambda f, ax: ax.hist(rna["expression_log"], bins=30))
positive = rna["expression"][rna["expression"] > 0]


def log_hist(f, ax):
    ax.hist(positive, bins=np.logspace(np.log10(positive.min()), np.log10(positive.max()), 31))
    ax.set_xscale("log")


figure("hist_log10.svg", log_hist)
# Compare fold changes in a scatter plot.
means = rna.groupby(["gene", "time"])["expression_log"].mean().unstack()
rna_fc = means.rename(columns={0: "t0", 4: "t4", 8: "t8"}).reset_index()
rna_fc.insert(1, "gene_biotype", rna_fc["gene"].map(rna.drop_duplicates("gene").set_index("gene")["gene_biotype"]))
rna_fc["time_8_vs_0"] = rna_fc["t8"] - rna_fc["t0"]
rna_fc["time_4_vs_0"] = rna_fc["t4"] - rna_fc["t0"]
x, y = rna_fc["time_4_vs_0"], rna_fc["time_8_vs_0"]
figure("fc.svg", lambda f, ax: ax.scatter(x, y, s=8, color="black"))
figure("fc_alpha.svg", lambda f, ax: ax.scatter(x, y, s=8, color="black", alpha=0.3))
figure("fc_blue.svg", lambda f, ax: ax.scatter(x, y, s=8, color="blue", alpha=0.3))
types = colours(sorted(rna_fc["gene_biotype"].unique()))


def by_type(f, ax, xs=x, ys=y, diagonal=False):
    for t, c in types.items():
        m = rna_fc["gene_biotype"] == t
        ax.scatter(xs[m], ys[m], s=8, color=c, alpha=0.3, label=t)
    if diagonal:
        ax.axline((0, 0), slope=1, color="black")
    ax.legend(fontsize=6, markerscale=2)


figure("fc_biotype.svg", by_type)
figure("fc_biotype_plot.svg", by_type)
figure("fc_diagonal.svg", lambda f, ax: by_type(f, ax, diagonal=True))
figure("fc_jitter.svg", lambda f, ax: by_type(f, ax, jitter(x, 0.02), jitter(y, 0.02), diagonal=True))


def hexes(f, ax):
    h = ax.hexbin(x, y, gridsize=30, mincnt=1)
    f.colorbar(h, ax=ax, label="count")
    ax.axline((0, 0), slope=1, color="black")


figure("fc_hex.svg", hexes)
# Compare the samples.
samples = sorted(rna["sample"].unique())
position = {s: i for i, s in enumerate(samples)}
sx = rna["sample"].map(position).to_numpy(dtype=float)
values = [rna.loc[rna["sample"] == s, "expression_log"] for s in samples]


def sample_axes(ax, turned=False):
    ax.set_xticks(range(len(samples)), samples, rotation=90 if turned else 0, fontsize=6)


def samples_points(f, ax):
    p = ax.scatter(sx, rna["expression_log"], c=rna["time"], cmap="Blues", s=6)
    f.colorbar(p, ax=ax, label="time")
    sample_axes(ax)


figure("samples_points.png", samples_points)
figure("samples_boxplot.svg", lambda f, ax: (ax.boxplot(values, positions=range(len(samples))), sample_axes(ax)))


def jitter_boxes(f, ax, boxes_first=False, turned=False, colour=None):
    def points():
        if colour is None:
            ax.scatter(jitter(sx), rna["expression_log"], s=4, color="tomato", alpha=0.2)
        else:
            for level, c in colour.items():
                m = rna["time"] == level
                ax.scatter(jitter(sx[m]), rna["expression_log"][m], s=4, color=c, alpha=0.2, label=str(level))
            ax.legend(title="as.factor(time)")

    def boxes():
        ax.boxplot(values, positions=range(len(samples)), patch_artist=False)

    (boxes(), points()) if boxes_first else (points(), boxes())
    sample_axes(ax, turned)


figure("samples_jitter_boxplot.png", jitter_boxes)
figure("samples_boxplot_jitter.png", lambda f, ax: jitter_boxes(f, ax, boxes_first=True))
figure("samples_turned.png", lambda f, ax: jitter_boxes(f, ax, turned=True))
blues = {0: "#132B43", 4: "#336A98", 8: "#56B1F7"}
figure("samples_time_number.png", lambda f, ax: jitter_boxes(f, ax, turned=True, colour=blues))
figure("samples_time_factor.png", lambda f, ax: jitter_boxes(f, ax, turned=True, colour=colours([0, 4, 8])))


def violins(f, ax, column):
    levels = colours(sorted(rna[column].unique()))
    for s in samples:
        rows = rna[rna["sample"] == s]
        part = ax.violinplot(rows["expression_log"], positions=[position[s]], showextrema=False)
        for body in part["bodies"]:
            body.set_facecolor(levels[rows[column].iloc[0]])
            body.set_alpha(1)
    sample_axes(ax, True)


figure("violin_time.png", lambda f, ax: violins(f, ax, "time"))
figure("violin_sex.png", lambda f, ax: violins(f, ax, "sex"))
medians = rna.groupby("sample")["expression_log"].median().reset_index(name="median").sort_values("median", ascending=False)
# Draw lines over time.
genes_selected = rna_fc.sort_values("time_8_vs_0", ascending=False)["gene"].head(10).tolist()
sub_rna = rna[rna["gene"].isin(genes_selected)]
mean_exp_by_time = sub_rna.groupby(["gene", "time"])["expression_log"].mean().reset_index(name="mean_exp")
print(mean_exp_by_time)
ordered = mean_exp_by_time.sort_values("time", kind="stable")
figure("lines_one.svg", lambda f, ax: ax.plot(ordered["time"], ordered["mean_exp"], color="black"))


def gene_lines(f, ax, coloured):
    for i, (g, rows) in enumerate(mean_exp_by_time.groupby("gene")):
        ax.plot(rows["time"], rows["mean_exp"], color=f"C{i}" if coloured else "black", label=g)
    if coloured:
        ax.legend()


figure("lines_genes.svg", lambda f, ax: gene_lines(f, ax, False))
figure("lines_colours.svg", lambda f, ax: gene_lines(f, ax, True))


# Split into panels.
def panels(file, table, facet, colour=None, free_y=False, size=(7, 7), title=None, xlabel=None, ylabel=None,
           fontsize=None, linewidth=1.0, palette=None, labels=None, legend_title=None, grid=None):
    keys = sorted(table[facet].unique(), key=lambda k: (len(str(k)), str(k)) if facet == "chromosome_name" else str(k))
    n = len(keys)
    cols = int(np.ceil(np.sqrt(n)))
    rows = int(np.ceil(n / cols))
    fig, axes = plt.subplots(rows, cols, figsize=size, sharey=not free_y, sharex=True, squeeze=False)
    levels = colours(sorted(table[colour].unique()), palette) if colour else None
    for ax, key in zip(axes.flat, keys):
        part = table[table[facet] == key]
        if colour:
            for i, (level, c) in enumerate(levels.items()):
                p = part[part[colour] == level]
                ax.plot(p["time"], p["mean_exp"], color=c, linewidth=linewidth, label=labels[i] if labels else level)
        else:
            ax.plot(part["time"], part["mean_exp"], color="black", linewidth=linewidth)
        ax.set_title(str(key), fontsize=fontsize or 9)
        if grid:
            ax.grid(color=grid)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    if colour:
        handles, names = axes.flat[0].get_legend_handles_labels()
        fig.legend(handles, names, title=legend_title or colour, loc="upper center" if grid else "center right")
    if title:
        fig.suptitle(title, fontsize=(fontsize or 10) * 1.2)
    if xlabel:
        fig.supxlabel(xlabel, fontsize=fontsize)
    if ylabel:
        fig.supylabel(ylabel, fontsize=fontsize)
    fig.savefig(file)
    plt.close(fig)


panels("facet_genes.svg", mean_exp_by_time, "gene")
panels("facet_free_y.svg", mean_exp_by_time, "gene", free_y=True)
mean_exp_by_time_sex = sub_rna.groupby(["gene", "time", "sex"])["expression_log"].mean().reset_index(name="mean_exp")
print(mean_exp_by_time_sex)
panels("facet_sex.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True)
panels("facet_sex_white.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True)
mean_exp_by_chromosome = rna.groupby(["chromosome_name", "time"])["expression_log"].mean().reset_index(name="mean_exp")
panels("facet_chromosomes.svg", mean_exp_by_chromosome, "chromosome_name", free_y=True, size=(9.7, 9.7))


def sex_grid(file, by_rows):
    fig, axes = plt.subplots(2 if by_rows else 1, 1 if by_rows else 2, figsize=(7, 7), sharex=True, sharey=True)
    for ax, sex in zip(axes, ["Female", "Male"]):
        part = mean_exp_by_time_sex[mean_exp_by_time_sex["sex"] == sex]
        for i, (g, rows) in enumerate(part.groupby("gene")):
            ax.plot(rows["time"], rows["mean_exp"], color=f"C{i}", label=g)
        ax.set_title(sex)
    axes[-1].legend(fontsize=7)
    fig.savefig(file)
    plt.close(fig)


sex_grid("facet_sex_rows.svg", True)
sex_grid("facet_sex_columns.svg", False)
# Name the axes and set the text.
labels = dict(title="Mean gene expression by duration of the infection", xlabel="Duration of the infection (in days)", ylabel="Mean gene expression")
panels("labels.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, size=(9.7, 6.9), **labels)
panels("labels_large.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, size=(9.7, 6.9), fontsize=16, **labels)
panels("labels_blue.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, size=(9.7, 6.9), fontsize=16, grid="#CAE1FF", **labels)


def blue_hist(f, ax):
    ax.hist(rna["expression_log"], bins=20)
    ax.grid(color="#CAE1FF")
    ax.tick_params(colors="#27408B", labelsize=12)
    ax.set_xlabel("expression_log", fontsize=16)


figure("hist_blue.svg", blue_hist)
# Change the lines and colours.
panels("facet_sex_plain.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True)
panels("facet_sex_thick.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, linewidth=1.5 * 2)
panels("facet_sex_renamed.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, labels=["F", "M"], legend_title="Gender")
panels("facet_sex_dark2.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, labels=["F", "M"], legend_title="Gender", palette=["#1B9E77", "#D95F02"])
panels("facet_sex_manual.svg", mean_exp_by_time_sex, "gene", "sex", free_y=True, labels=["F", "M"], legend_title="Gender", palette=["royalblue", "deeppink"])
# Put plots together.
chromosomes = [str(i) for i in range(1, 20)] + ["X", "Y"]
counted = rna[["chromosome_name", "gene"]].drop_duplicates()["chromosome_name"].value_counts().reindex(chromosomes)


def chromosome_bars(ax):
    ax.bar(chromosomes, counted.values, color="seagreen")
    ax.set_yscale("log")
    ax.set_xlabel("chromosome")
    ax.set_ylabel("log10(n genes)")


def sex_boxes(ax):
    for i, sex in enumerate(["Female", "Male"]):
        data = [rna.loc[(rna["time"] == t) & (rna["sex"] == sex), "expression_log"] for t in [0, 4, 8]]
        b = ax.boxplot(data, positions=np.arange(3) + (i - 0.5) * 0.38, widths=0.34)
        for part in ["boxes", "whiskers", "caps", "medians"]:
            plt.setp(b[part], color=f"C{3 if i == 0 else 0}")
    ax.set_xticks(range(3), ["0", "4", "8"])
    ax.set_xlabel("time")
    ax.set_ylabel("Mean gene exp")


figure("genes_per_chromosome.svg", lambda f, ax: chromosome_bars(ax))
figure("boxplot_sex.svg", lambda f, ax: sex_boxes(ax))


def composed(file, layout, size=(7, 7)):
    fig = plt.figure(figsize=size)
    axes = fig.subplot_mosaic(layout)
    for key, ax in axes.items():
        chromosome_bars(ax) if key in "AB" else sex_boxes(ax)
    fig.tight_layout()
    fig.savefig(file)
    plt.close(fig)


composed("side_by_side.svg", [["A", "C"]])
composed("stacked.svg", [["A"], ["C"]])
composed("stacked_ncol.svg", [["A"], ["C"]])
composed("four.svg", [["A", "A"], ["B", "C"], ["D", "D"]])
composed("four_nested.svg", [["A", "A"], ["B", "C"], ["D", "D"]])
composed("grid_arrange.svg", [["A", "C"]], size=(10, 7))
# Draw with base graphics.
fig, axes = plt.subplots(1, 3, figsize=(12, 4))
titles = ["First layer, produced with plot(1:20)", "A horizontal red line, added with abline(h = 10)", "A rectangle, added with rect(5, 5, 15, 15)"]
for i, ax in enumerate(axes):
    ax.scatter(range(1, 21), range(1, 21), facecolors="none", edgecolors="black")
    ax.set_title(titles[i], fontsize=9)
    if i >= 1:
        ax.axhline(10, color="red")
    if i == 2:
        ax.add_patch(plt.Rectangle((5, 5), 10, 10, fill=False, linewidth=3))
fig.savefig("painter.svg")
plt.close(fig)
draws = rng.normal(size=100)
fig, axes = plt.subplots(2, 2, figsize=(8, 8))
axes[0, 0].boxplot(draws)
axes[0, 0].set_title("Boxplot of rnorm(100)")
axes[0, 1].boxplot(draws.reshape(10, 10, order="F"))
axes[0, 1].set_title("Boxplot of matrix(rnorm(100), ncol = 10)")
axes[1, 0].hist(draws, bins="sturges", color="lightgrey", edgecolor="black")
axes[1, 0].set_title("Histogram of rnorm(100)")
axes[1, 1].hist(draws, bins="sturges", color="lightgrey", edgecolor="black")
axes[1, 1].set_title("Histogram of matrix(rnorm(100), ncol = 10)")
fig.savefig("base_methods.svg")
plt.close(fig)
# Save the summaries.
rna_fc[["gene", "gene_biotype", "t0", "t4", "t8", "time_8_vs_0", "time_4_vs_0"]].to_csv("rna_fc.csv", index=False)
medians.to_csv("sample_medians.csv", index=False)
