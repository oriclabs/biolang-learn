"""The homework with PyDESeq2, the Python version of DESeq2, scikit-learn, matplotlib-venn and matplotlib, written by us.

PyDESeq2 has no local regression: where the dispersions do not follow its curve it takes one value, their mean.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib_venn import venn3, venn3_circles
from matplotlib_venn.layout.venn3 import DefaultLayoutAlgorithm
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from scipy.cluster.hierarchy import dendrogram, linkage
from sklearn.decomposition import PCA

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial", "font.size": 11})
# The colours of ggplot for two groups, those of pheatmap for the bars, and the course's six YlOrRd.
TWO = {"cKO": "#F8766D", "WT": "#00BFC4"}
BARS = {"genotype": {"cKO": "#96CA00", "WT": "#FF9289"}, "sample": {"ChIPseq": "#00DAE0", "input": "#E199FF"}}
YL_OR_RD = ["#FFFFB2", "#FED976", "#FEB24C", "#FD8D3C", "#F03B20", "#BD0026"]


def bw(axes):
    """ggplot's theme_bw: a white panel in a dark border and grey grid."""
    for side in axes.spines.values():
        side.set_color("#333333")
    axes.grid(color="#EBEBEB")
    axes.set_axisbelow(True)


def heatmap(alike, meta, file):
    """pheatmap(alike, color = YlOrRd, annotation = meta): rows and columns clustered,
    complete linkage of Euclidean distances, two bars above."""
    tree = linkage(alike.values, "complete")
    figure = plt.figure(figsize=(7, 6))
    top = figure.add_axes([0.2, 0.83, 0.5, 0.12])
    side = figure.add_axes([0.05, 0.15, 0.14, 0.6])
    cells = figure.add_axes([0.2, 0.15, 0.5, 0.6])
    key = figure.add_axes([0.85, 0.4, 0.025, 0.26])
    order = dendrogram(tree, ax=top, color_threshold=0, above_threshold_color="black", no_labels=True)["leaves"]
    dendrogram(tree, ax=side, orientation="left", color_threshold=0, above_threshold_color="black", no_labels=True)
    side.invert_yaxis()
    for axes in (top, side):
        axes.set_axis_off()
    names = alike.index[order]
    for (what, colours), bottom in zip(BARS.items(), (0.755, 0.79)):
        bar = figure.add_axes([0.2, bottom, 0.5, 0.03])
        bar.imshow([[matplotlib.colors.to_rgb(colours[meta.loc[n, what]]) for n in names]], aspect="auto")
        bar.set_axis_off()
    image = cells.imshow(alike.loc[names, names], cmap=ListedColormap(YL_OR_RD), aspect="auto")
    cells.set_xticks(range(len(names)), names, rotation=90)
    cells.set_yticks(range(len(names)), names)
    cells.yaxis.tick_right()
    cells.tick_params(length=0)
    cells.set_xticks([x - 0.5 for x in range(1, len(names))], minor=True)
    cells.set_yticks([x - 0.5 for x in range(1, len(names))], minor=True)
    cells.grid(which="minor", color="#999999", linewidth=0.5)
    figure.colorbar(image, cax=key)
    for (what, colours), at in zip(BARS.items(), (0.97, 0.84)):
        handles = [matplotlib.patches.Patch(color=c, label=g) for g, c in colours.items()]
        figure.legend(handles=handles, title=what, loc="upper left", bbox_to_anchor=(0.83, at), frameon=False)
    figure.savefig(file)
    plt.close(figure)


# Read the reads of the ChIP and input samples.
raw = pd.read_csv("data/multiBAMsummary.tab", sep="\t")
names = [f"{g}_{r}" for g in ("cKO", "WT") for r in ("1", "2", "3", "i1", "i2", "i3")]
counts = raw[[f"'{n}'" for n in names]].set_axis(names, axis=1).astype(int)
counts.index = raw.iloc[:, 0].astype(str) + ":" + raw["'start'"].astype(str)
meta = pd.DataFrame({"genotype": [n.split("_")[0] for n in names], "sample": ["input" if "i" in n else "ChIPseq" for n in names]}, index=names)
print(f"bins {len(counts)} samples {len(names)}")
for n in names:
    print(f"{n} {counts[n].sum()} reads")

# Draw the samples on the principal components.
dds = DeseqDataSet(counts=counts.T, metadata=meta, design="~sample + genotype", inference=DefaultInference(n_cpus=1), quiet=True)
dds.vst(use_design=False)
level = pd.DataFrame(dds.layers["vst_counts"].T, index=counts.index, columns=names)
pca = PCA()
scores = pca.fit_transform(level.T.values)
share = pca.explained_variance_ratio_ * 100
print(f"PC1 {share[0]:.1f}% PC2 {share[1]:.1f}% PC3 {share[2]:.1f}%")
# The sign of a component means nothing: turn each so that cKO_1 is positive.
scores = scores * np.where(scores[0] < 0, -1, 1)
places = pd.DataFrame({"sample": names, "genotype": meta["genotype"].values, "kind": meta["sample"].values,
                       "PC1": scores[:, 0], "PC2": scores[:, 1], "PC3": scores[:, 2]})
for s in places.itertuples():
    print(f"{s.sample} {s.PC1:.2f} {s.PC2:.2f} {s.PC3:.2f}")
figure, axes = plt.subplots(figsize=(7, 5))
for s in places.itertuples():
    axes.scatter(s.PC1, s.PC2, color=TWO[s.genotype], marker="o" if s.kind == "ChIPseq" else "^")
# Names of neighbours are moved apart, each with a line to its point.
gap = 0.06 * (places["PC2"].max() - places["PC2"].min())
for right in (True, False):
    side = places[(places["PC1"] > 0) == right].sort_values("PC2")
    at = -np.inf
    for s in side.itertuples():
        at = max(at + gap, s.PC2)
        axes.annotate(s.sample, (s.PC1, s.PC2), xytext=(side["PC1"].max() + 40, at), va="center", color=TWO[s.genotype],
                      arrowprops={"arrowstyle": "-", "color": TWO[s.genotype], "linewidth": 0.5})
span = places["PC1"].max() - places["PC1"].min()
axes.set_xlim(places["PC1"].min() - 0.3 * span, places["PC1"].max() + 0.3 * span)
axes.set_xlabel(f"PC1 ({share[0]:.0f}% of variance)", fontsize=16.5)
axes.set_ylabel(f"PC2 ({share[1]:.0f}% of variance)", fontsize=16.5)
axes.tick_params(labelsize=13.75)
bw(axes)
marks = [plt.Line2D([], [], marker="o", ls="", color=c, label=g) for g, c in TWO.items()]
marks += [plt.Line2D([], [], marker=m, ls="", color="black", label=k) for k, m in (("ChIPseq", "o"), ("input", "^"))]
axes.legend(handles=marks, loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
figure.tight_layout()
figure.savefig("pca.svg")
plt.close(figure)

# Find out why one sample lies apart.
chrom = raw.iloc[:, 0]
numbered = counts.values[chrom.str.fullmatch(r"chr\d+")]
sex = pd.DataFrame({"sample": names, "x": np.median(counts.values[chrom == "chrX"], axis=0) / np.median(numbered, axis=0),
                    "y": counts.values[chrom == "chrY"].mean(axis=0) / numbered.mean(axis=0)})
for s in sex.itertuples():
    print(f"{s.sample}: X {s.x:.2f}, Y {s.y:.3f}")

# Draw how alike every pair of samples is.
alike = level.corr()
for g in ("ChIPseq", "input", "one of each"):
    r = [alike.loc[a, b] for i, a in enumerate(names) for b in names[:i]
         if (meta["sample"][a] if meta["sample"][a] == meta["sample"][b] else "one of each") == g]
    print(f"{g}: {len(r)} pairs, {min(r):.3f} to {max(r):.3f}")
heatmap(alike, meta, "heatmap.svg")

# Merge the peaks of the cKO replicates.
reps = ["cKO_H3K27ac_ChIPseq_REP1", "cKO_H3K27ac_ChIPseq_REP2", "cKO_H3K27ac_ChIPseq_REP3"]
peaks = [pd.read_csv(f"data/{r}_peaks.narrowPeak", sep="\t", header=None, usecols=[0, 1, 2, 6], names=["chrom", "start", "end", "signal"]).assign(rep=k)
         for k, r in enumerate(reps)]
# A peak runs from start to end, both included, as ChIPpeakAnno reads them; the next joins while it begins
# at or before the end of the region.
every = pd.concat(peaks).sort_values(["chrom", "start", "end"], kind="stable").reset_index(drop=True)
regions = []
for chrom, one in every.groupby("chrom", sort=False):
    start = end = None
    members = set()
    for s, e, k in zip(one["start"], one["end"], one["rep"]):
        if start is not None and s <= end:
            end = max(end, e)
            members.add(k)
            continue
        if start is not None:
            regions.append((chrom, start, end, frozenset(members)))
        start, end, members = s, e, {k}
    regions.append((chrom, start, end, frozenset(members)))
merged = pd.DataFrame(regions, columns=["chrom", "start", "end", "members"])
print(f"regions {len(merged)}")
merged["group"] = merged["members"].map(lambda m: "&".join(f"REP{k + 1}" for k in sorted(m)))
counts = merged["group"].value_counts().rename_axis("group").reset_index(name="count")
for c in counts.itertuples():
    print(f"{c.group} {c.count}")

# Draw the overlaps.
size = dict(zip(counts["group"], counts["count"]))
order = ["REP1", "REP2", "REP1&REP2", "REP3", "REP1&REP3", "REP2&REP3", "REP1&REP2&REP3"]
figure, axes = plt.subplots(figsize=(7, 7))
# Circles of equal size, as VennDiagram draws them for the course: matplotlib-venn would scale them to the counts.
equal = DefaultLayoutAlgorithm(fixed_subset_sizes=(1, 1, 1, 1, 1, 1, 1))
drawn = venn3(subsets=(1, 1, 1, 1, 1, 1, 1), set_labels=reps, ax=axes, set_colors=("#CC79A7", "#56B4E9", "#F0E442"),
              alpha=0.5, layout_algorithm=equal)
for code, group in zip(("100", "010", "110", "001", "101", "011", "111"), order):
    drawn.get_label_by_id(code).set_text(f"{size.get(group, 0)}")
for label in drawn.set_labels:
    label.set_fontsize(9)
for label, colour in zip(drawn.set_labels, ("#D55E00", "#0072B2", "#E69F00")):
    label.set_color(colour)
circles = venn3_circles(subsets=(1, 1, 1, 1, 1, 1, 1), ax=axes, linewidth=1.5, layout_algorithm=equal)
for circle, colour in zip(circles, ("#D55E00", "#0072B2", "#E69F00")):
    circle.set_edgecolor(colour)
figure.savefig("venn.svg")
plt.close(figure)

# Columns of combinations, largest first, over a matrix of dots; each replicate's peaks to the left.
# A replicate's size is the number of regions it is in, as UpSetR counts it; the largest is drawn at the bottom.
in_set = {r: int(counts.loc[counts["group"].str.split("&").map(lambda g: r in g), "count"].sum()) for r in ("REP1", "REP2", "REP3")}
names = sorted(in_set, key=lambda r: -in_set[r])
figure = plt.figure(figsize=(7, 5))
bars = figure.add_axes([0.5, 0.42, 0.48, 0.52])
dots = figure.add_axes([0.5, 0.1, 0.48, 0.3], sharex=bars)
sizes = figure.add_axes([0.03, 0.1, 0.12, 0.3], sharey=dots)
x = range(len(counts))
bars.bar(x, counts["count"], color="#464646", width=0.7)
for i, c in zip(x, counts["count"]):
    bars.text(i, c, str(c), ha="center", va="bottom", fontsize=8)
bars.set_ylabel("Intersection Size")
bars.spines[["top", "right", "bottom"]].set_visible(False)
bars.tick_params(axis="x", bottom=False, labelbottom=False)
for i, g in zip(x, counts["group"]):
    inside = [names.index(n) for n in g.split("&")]
    dots.scatter([i] * 3, range(3), color="#E0E0E0", s=60, zorder=2)
    dots.scatter([i] * len(inside), inside, color="#464646", s=60, zorder=3)
    if len(inside) > 1:
        dots.plot([i, i], [min(inside), max(inside)], color="#464646", linewidth=2, zorder=2)
dots.set_yticks(range(3), [r.replace("REP", "cKO_H3K27ac_ChIPseq_REP") for r in names], fontsize=9)
dots.tick_params(left=False, bottom=False, labelbottom=False)
for side in dots.spines.values():
    side.set_visible(False)
sizes.barh(range(3), [in_set[r] for r in names], color="#464646", height=0.5)
sizes.invert_xaxis()
sizes.set_xlabel("Set Size")
sizes.tick_params(left=False, labelleft=False)
sizes.spines[["top", "left", "right"]].set_visible(False)
figure.savefig("upset.svg")
plt.close(figure)

# Look at the peaks that only one replicate has.
# A replicate is alone in a region when no other has a peak there; all its peaks in that region count.
single = merged[merged["members"].map(len) == 1]
alone = []
for k, one in enumerate(peaks):
    own = 0
    signals = []
    for chrom, places_of in single[single["members"].map(lambda m: k in m)].groupby("chrom"):
        here = one[one["chrom"] == chrom]
        starts = np.sort(places_of["start"].to_numpy())
        inside = np.isin(here["start"], starts)
        own += int(inside.sum())
        signals.append(here["signal"][inside])
    alone.append({"replicate": f"REP{k + 1}", "peaks": len(one), "alone": own,
                  "median_all": one["signal"].median(), "median_alone": pd.concat(signals).median()})
alone = pd.DataFrame(alone)
for a in alone.itertuples():
    print(f"{a.replicate}: {a.alone} of {a.peaks} peaks alone, median enrichment {a.median_alone:.2f} against {a.median_all:.2f}")

# Save the results.
places.to_csv("pca.csv", index=False)
alike.rename_axis("sample").to_csv("correlation.csv")
sex.to_csv("sex.csv", index=False)
counts.to_csv("counts.csv", index=False)
alone.to_csv("alone.csv", index=False)
print("saved pca.csv correlation.csv sex.csv counts.csv alone.csv")
