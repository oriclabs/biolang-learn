"""Which genes change? Read counts of mouse cerebellum before and 4 and 8 days
after influenza infection, tested gene by gene with DESeq2's model.

Study GSE96870: 22 samples, female and male mice at day 0, 4 and 8.
"""
import biolang as bl
import numpy as np
import pandas as pd

counts_all = pd.read_csv("data/GSE96870_counts_cerebellum.csv")
samples = pd.read_csv("data/GSE96870_coldata_cerebellum.csv")
genes_info = pd.read_csv("data/GSE96870_rowranges.tsv", sep="\t", dtype={"ENTREZID": str})

# Put the samples in order and leave out genes with too few reads.
# As in the last lesson: grouped by sex and day, and a gene needs more than 5
# reads over all 22 samples.
groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"]
samples["Label"] = samples["sex"] + "_" + samples["time"] + "_" + samples["mouse"].astype(str)
samples["Group"] = samples["sex"] + "_" + samples["time"]
info = samples.iloc[np.argsort([groups.index(g) for g in samples["Group"]], kind="stable")].reset_index(drop=True)
names = list(info["sample"])
counts = counts_all.loc[counts_all[names].sum(axis=1) > 5, ["gene"] + names].reset_index(drop=True)
print(f"genes {len(counts)} samples {len(names)}")

# Fit the model.
# The design ~ sex + time: one coefficient for male against female, and one
# each for day 4 and day 8 against day 0. The fit works out the size factors,
# each gene's dispersion, and shrinks the dispersions towards a trend.
design = bl.model_matrix(info, "~ sex + time", {"rows": "sample", "reference": {"sex": "Female", "time": "Day0"}})
print(f"coefficients [{', '.join(bl.colnames(design))}]")
fit = bl.nb_fit(counts, design)
bl.save_png(bl.dispersion_plot(fit, {"width": 700, "height": 700}), "dispersions.png")


# Test day 8 against day 0.
# A Wald test of the day 8 coefficient. The model holds sex, so the change is
# the one seen in both sexes.
def show(name, s):
    print(f"{name}: up {s['up']} down {s['down']} outliers {s['outliers']} low mean {s['low_mean']}")


def r_round(x, digits):
    """BioLang's round(): half away from zero, shown without trailing zeros."""
    v = float(np.sign(x) * np.floor(abs(x) * 10 ** digits + 0.5) / 10 ** digits)
    return repr(v).rstrip("0").rstrip(".") if "." in repr(v) else repr(v)


day8 = bl.nb_test(fit, "timeDay8", {"alpha": 0.1})
show("day 8 against day 0", day8["summary"])
results = day8["results"].to_pandas()
top = results[results["pvalue"].notna()].sort_values("pvalue", kind="stable").head(6)
for g in top.itertuples():
    print(f"  {g.gene} mean {r_round(g.base_mean, 1)} log2fc {r_round(g.log2fc, 3)} p {g.pvalue:.3e}")

# Test male against female.
# The same fit answers it: only the coefficient changes.
show("male against female", bl.nb_test(fit, "sexMale", {"alpha": 0.1})["summary"])

# Leave out no genes before the adjustment.
# By default genes with a low mean are left out of the adjustment of the
# p-values when that finds more genes.
show("day 8, nothing left out", bl.nb_test(fit, "timeDay8", {"alpha": 0.1, "filter": False})["summary"])

# Draw the changes against the mean.
# plotMA: the log fold change of each gene against its mean, the genes found in
# blue. Then the same with the changes shrunk: genes with few reads tell little,
# so their changes shrink towards 0.
shrunk = bl.nb_shrink(fit, "timeDay8")
genes = results.assign(shrunk=shrunk["results"].to_pandas()["log2fc"].values)


def ma(column):
    # plotMA's y range: 1.1 times the 99th percentile of the sizes of the changes.
    edge = float(np.quantile(genes[column].dropna().abs(), 0.99)) * 1.1
    return bl.ma_plot(genes, {"a": "base_mean", "m": column, "alpha": 0.1, "x_scale": "log10", "y_limits": [-edge, edge],
                              "title": "", "xlabel": "mean of normalized counts", "ylabel": "log fold change",
                              "width": 700, "height": 700})


bl.save_png(ma("log2fc"), "ma.png")
bl.save_png(ma("shrunk"), "ma_shrunk.png")

# Draw the ten genes that change most surely.
# Their vst levels, each gene scaled to mean 0 and standard deviation 1, the
# genes clustered and the samples in their order.
ten = genes[genes["pvalue"].notna()].sort_values("pvalue", kind="stable").head(10)
level = bl.vst(counts, {"nsub": 1000}).to_pandas()
scaled = []
for g in ten["gene"]:
    v = level.loc[g, names].to_numpy(dtype=float)
    scaled.append(list((v - v.mean()) / v.std(ddof=1)))
bl.save_svg(bl.clustered_heatmap(bl.matrix(scaled), {
    "order": "hierarchical", "distance": "euclidean", "linkage": "complete", "dendrogram": "rows",
    "style": "complexheatmap", "column_order": list(info["Label"]), "annotation_order": ["time", "sex"],
    "row_labels": list(ten["gene"]), "col_labels": list(info["Label"]), "legend_title": "scaled vst",
    "column_annotations": {"time": list(info["time"]), "sex": list(info["sex"])},
    "annotation_colors": {"time": {"Day0": "#E69F00", "Day4": "#56B4E9", "Day8": "#009E73"},
                          "sex": {"Female": "#CC79A7", "Male": "#0072B2"}},
    "width": 700, "height": 700}), "top_genes.svg")

# Save the results.
# Each gene's test with where it lies and what it is.
place = genes_info[["gene", "seqnames", "start", "end", "strand", "ENTREZID", "product", "gbkey"]]
out = genes[["gene", "base_mean", "log2fc", "se", "stat", "pvalue", "padj", "shrunk"]].merge(place, on="gene", how="left")
out.to_csv("Day8vsDay0.csv", index=False)
ten[["gene", "base_mean", "log2fc", "pvalue", "padj"]].to_csv("top_genes.csv", index=False)
print("saved Day8vsDay0.csv, top_genes.csv and the plots")
