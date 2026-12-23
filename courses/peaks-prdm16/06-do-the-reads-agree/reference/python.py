# The same views from the bigWig files with pybigtools, which reads them, and matplotlib, which draws them.
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pybigtools

# Open the tracks.
files = ["WT_H3K27ac_ChIPseq_REP3", "WT_H3K27ac_input_REP3", "cKO_H3K27ac_ChIPseq_REP3", "cKO_H3K27ac_input_REP3"]
names = ["WT ChIP Rep_3", "WT Input Rep_3", "cKO ChIP Rep_3", "cKO Input Rep_3"]
short = ["wt_chip", "wt_input", "cko_chip", "cko_input"]
bigwig = [pybigtools.open(f"data/{f}.bigWig") for f in files]
bed = lambda f: pd.read_csv(f, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
wt_sites, cko_sites = bed("data/WT_enriched.bed"), bed("data/cKO_enriched.bed")
print(len(wt_sites), "sites stronger in WT,", len(cko_sites), "stronger in cKO")

# See what one read is worth.
# The summary in the file's header holds the smallest value and the sum of all values.
whole = [b.info()["summary"] for b in bigwig]
depth = pd.DataFrame({"track": names, "one_read": [w["min"] for w in whole],
                      "reads": [round(1e6 / w["min"]) for w in whole], "area": [w["sum"] for w in whole]})
depth.to_csv("depth.csv", index=False)
print(depth.to_string(index=False))

# Draw the whole genome.
main = [f"chr{c}" for c in [*range(1, 20), "X", "Y"]]
width, rows, centre, before = 5_000_000, [], [], 0
for chrom in main:
    size = bigwig[0].chroms(chrom)
    whole_bins = size // width
    means = [np.concatenate([b.values(chrom, 0, whole_bins * width, bins=whole_bins, exact=True, uncovered=0, fillna=0),
                             b.values(chrom, whole_bins * width, size, bins=1, exact=True, uncovered=0, fillna=0)]) for b in bigwig]
    for i, values in enumerate(zip(*means)):
        start, end = i * width, min((i + 1) * width, size)
        rows.append([f"{chrom}:{start}", *values])
        centre.append((before + (start + end) / 2) / 1e6)
    before += size
genome = pd.DataFrame(rows, columns=["bin", *short])
genome.to_csv("genome.csv", index=False)
fig, axes = plt.subplots(4, 1, figsize=(8, 6), sharex=True, sharey=True)
for ax, column, name in zip(axes, short, names):
    ax.vlines(centre, 0, genome[column], color="#0000B2", linewidth=0.8)
    ax.set_title(name, fontsize=9, loc="left")
axes[-1].set_xlabel("Position in the genome, chr1 to chr19, X and Y (Mb)")
fig.supylabel("Mean of 5 Mb", fontsize=10)
fig.tight_layout()
fig.savefig("genome.svg")

# Go to one site.
# A region is written from 1 with both ends included; the file counts from 0 and leaves the end out.
def split(place):
    chrom, ends = place.split(":")
    start, end = map(int, ends.split("-"))
    return chrom, start, end

def view(place):
    chrom, start, end = split(place)
    # The file holds whole intervals; pybigtools cuts them at the ends of the region.
    return [list(b.records(chrom, start - 1, end)) for b in bigwig]

place = "chr13:64399764-64402164"
signal = view(place)
pd.DataFrame([[f"{name} {s}", e, v] for name, track in zip(names, signal) for s, e, v in track],
             columns=["interval", "end", "value"]).to_csv("intervals.csv", index=False)

def draw(file, place, signal, limits, titles, colours):
    chrom, start, end = split(place)
    fig, axes = plt.subplots(6, 1, figsize=(8, 8), sharex=True, height_ratios=[3, 3, 3, 3, 1.5, 1.5])
    for ax, track, top, title, colour in zip(axes, signal, limits, titles, colours):
        ax.bar([s for s, _, _ in track], [v for _, _, v in track], width=[e - s for s, e, _ in track], align="edge", color=colour, edgecolor=colour, linewidth=0.5)
        ax.set_ylim(0, top * 1.05)
        ax.set_title(title, fontsize=9, loc="left")
    for ax, sites, title, colour in zip(axes[4:], [wt_sites, cko_sites], ["WT sites", "cKO sites"], ["#0000B2", colours[2]]):
        found = sites[(sites.chrom == chrom) & (sites.start < end) & (sites.end >= start)]
        ax.broken_barh([(s, e - s) for s, e in zip(found.start, found.end)], (0.2, 0.6), color=colour)
        ax.set_ylim(0, 1)
        ax.set_yticks([])
        ax.set_title(title, fontsize=9, loc="left")
    axes[-1].set_xlim(start - 1, end)
    axes[-1].ticklabel_format(axis="x", useOffset=False, style="plain")
    axes[-1].set_xlabel(chrom)
    fig.tight_layout()
    fig.savefig(file)
    plt.close(fig)

highest = lambda signal: [max(v for _, _, v in track) for track in signal]
blue, coloured = ["#0000B2"] * 4, ["#0000B2", "#0000B2", "#FF8C00", "#FF8C00"]
own = highest(signal)
draw("own_ranges.svg", place, signal, own, files, blue)

# Give the tracks one range.
draw("range_0_2.svg", place, signal, [2, *own[1:]], files, blue)
draw("one_range.svg", place, signal, [max(own)] * 4, names, coloured)

# Judge three sites.
sites = ["chr13:64400764-64401164", "chr1:131492210-131492610", "chr7:130677389-130677789"]
views = ["chr13:64398361-64403563", "chr1:131490297-131494519", "chr7:130674445-130680728"]
ranges, judged = [], []
for site, wide in zip(sites, views):
    signal = view(wide)
    top = highest(signal)
    draw(f"site_{wide.split(':')[0]}.svg", wide, signal, [max(top)] * 4, names, coloured)
    ranges.append([wide, *top, max(top)])
    chrom, start, end = split(site)
    means = [b.values(chrom, start - 1, end, bins=1, exact=True, uncovered=0, fillna=0)[0] for b in bigwig]
    listed = [((bed.chrom == chrom) & (bed.start < end) & (bed.end >= start)).sum() for bed in (wt_sites, cko_sites)]
    judged.append([site, *means, *listed])
ranges = pd.DataFrame(ranges, columns=["view", *short, "shared"])
judged = pd.DataFrame(judged, columns=["site", *short, "wt_list", "cko_list"])
ranges.to_csv("ranges.csv", index=False)
judged.to_csv("sites.csv", index=False)
print(ranges.to_string(index=False))
print(judged.to_string(index=False))
