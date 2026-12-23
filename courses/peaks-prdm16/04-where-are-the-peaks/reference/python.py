"""The same question with sqlite3, NumPy, pandas and matplotlib, written by us: Biopython reads no gene
models and has no annotation of peaks. Both strands are treated alike, as in the BioLang program."""
import shutil
import sqlite3
import tarfile
from pathlib import Path

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


def unpack(archive, member):
    """The SQLite file of a Bioconductor package."""
    file = Path("data") / Path(member).name
    if not file.exists():
        with tarfile.open(archive) as t, t.extractfile(member) as source, open(file, "wb") as to:
            shutil.copyfileobj(source, to)
    return sqlite3.connect(f"file:{file.as_posix()}?mode=ro", uri=True)


# Read the peaks and the genes.
samples = {}
for name in ["WT1", "WT2", "WT3", "cKO1", "cKO2", "cKO3"]:
    file = f"data/{name[:-1]}_H3K27ac_ChIPseq_REP{name[-1]}_peaks.narrowPeak"
    # Start and end are taken as they stand, both included, as ChIPpeakAnno reads them.
    samples[name] = pd.read_csv(file, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "peak"])
names = list(samples)
txdb = unpack("data/TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz", "TxDb.Mmusculus.UCSC.mm10.knownGene/inst/extdata/TxDb.Mmusculus.UCSC.mm10.knownGene.sqlite")
org = unpack("data/org.Mm.eg.db_3.22.0.tar.gz", "org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite")
symbols = pd.read_sql("SELECT gene_id AS gene, symbol FROM genes JOIN gene_info USING (_id)", org)
tx = pd.read_sql("""SELECT _tx_id AS id, tx_chrom AS chrom, tx_start AS start, tx_end AS end, tx_strand AS strand, gene_id AS gene
                    FROM transcript LEFT JOIN gene USING (_tx_id) ORDER BY id""", txdb)
pieces = """SELECT _tx_id AS id, exon_rank AS number, exon_start AS start, exon_end AS end, cds_start, cds_end
            FROM splicing JOIN exon USING (_exon_id) LEFT JOIN cds USING (_cds_id) ORDER BY id, number"""
exons = pd.read_sql(pieces, txdb).merge(tx[["id", "chrom", "strand", "gene"]], on="id")
print(f"transcripts {len(tx)}, of a known gene {tx.gene.notna().sum()}")

# An intron lies between an exon and the next; the untranslated ends are what the exons have outside the coding part.
plus = exons.strand == "+"
after = exons.groupby("id")[["start", "end"]].shift(-1)
introns = exons.assign(start=np.where(plus, exons.end + 1, after.end + 1), end=np.where(plus, after.start - 1, exons.start - 1))[after.start.notna()]
coding = exons.assign(low=exons.groupby("id").cds_start.transform("min"), high=exons.groupby("id").cds_end.transform("max")).dropna(subset="low")
left = coding[coding.start < coding.low].assign(end=lambda d: np.minimum(d.end, d.low - 1))
right = coding[coding.end > coding.high].assign(start=lambda d: np.maximum(d.start, d.high + 1))
five = pd.concat([left[left.strand == "+"], right[right.strand == "-"]])
three = pd.concat([right[right.strand == "+"], left[left.strand == "-"]])
of_genes = tx[tx.gene.notna()]
forward = of_genes.strand == "+"
downstream = of_genes.assign(number=1, start=np.where(forward, of_genes.end + 1, of_genes.start - 300), end=np.where(forward, of_genes.end + 300, of_genes.start - 1))
regions = {"five_prime_utr": five, "three_prime_utr": three, "exon": exons, "intron": introns, "downstream": downstream}


def overlapping(peaks, places):
    """Each pair of a peak and a place that share a base, as two arrays of row numbers, in the order of the places."""
    at_peak, at_place = [], []
    by_chrom = {c: np.asarray(i) for c, i in peaks.groupby("chrom").indices.items()}
    for chrom, rows in places.groupby("chrom").indices.items():
        if chrom not in by_chrom:
            continue
        mine = by_chrom[chrom]
        start, end = peaks.start.to_numpy()[mine], peaks.end.to_numpy()[mine]  # MACS2 sorts them, and they do not overlap
        first = np.searchsorted(end, places.start.to_numpy()[rows])
        many = np.maximum(np.searchsorted(start, places.end.to_numpy()[rows], side="right") - first, 0)
        step = np.arange(many.sum()) - np.repeat(np.cumsum(many) - many, many)
        at_peak.append(mine[np.repeat(first, many) + step])
        at_place.append(np.repeat(rows, many))
    return np.concatenate(at_peak), np.concatenate(at_place)


# Name the nearest gene and the feature of each peak.
sites = of_genes.assign(tss=np.where(forward, of_genes.start, of_genes.end))
sites["turn"] = sites.gene.rank(method="first")  # by gene ID, as text: the order in which ChIPseeker lists them
sites = sites.sort_values(["chrom", "tss", "turn"])


def nearest(peaks):
    """The transcript whose start is nearest, and how far: 0 over it, negative before it. Of several under one site, the first by gene ID."""
    found = []
    for chrom, one in peaks.groupby("chrom", sort=False):
        s = sites[sites.chrom == chrom]
        if s.empty:
            continue
        tss, last = s.tss.to_numpy(), len(s) - 1
        i = np.searchsorted(tss, one.start.to_numpy())
        before, behind = np.maximum(i - 1, 0), np.minimum(i, last)
        gap = lambda k: np.maximum(np.maximum(one.start.to_numpy() - tss[k], tss[k] - one.end.to_numpy()), 0)
        pick = np.where((gap(before) <= gap(behind)) & (gap(behind) > 0), before, behind)
        over = np.searchsorted(tss, one.end.to_numpy(), side="right")
        for k in np.flatnonzero(over - i > 1):
            pick[k] = i[k] + s.turn.to_numpy()[i[k]:over[k]].argmin()
        s = s.iloc[pick]
        after_it = np.where(tss[pick] < one.start.to_numpy(), 1, -1) * np.where(s.strand == "+", 1, -1)
        found.append(one.assign(gene=s.gene.to_numpy(), gene_start=s.start.to_numpy(), gene_end=s.end.to_numpy(), gene_strand=s.strand.to_numpy(), distance=gap(pick) * after_it))
    return pd.concat(found).reset_index(drop=True)


def annotate(name):
    a = nearest(samples[name])
    for kind in reversed(regions):  # the most important last, so that it stays
        at_peak, at_place = overlapping(a, regions[kind])
        a[kind] = np.isin(np.arange(len(a)), at_peak)
        if kind in ("exon", "intron"):
            # Of several transcripts, the first by strand (+ before -), start and end says which exon or intron it is.
            t = tx.sort_values(["strand", "start", "end", "id"], key=lambda c: c.map({"+": 0, "-": 1}) if c.name == "strand" else c)
            rank = pd.Series(np.arange(len(t)), index=t.id)
            r = regions[kind]
            order = pd.DataFrame({"peak": at_peak, "rank": r.id.map(rank).to_numpy()[at_place], "number": r.number.to_numpy()[at_place]})
            number = order.sort_values(["peak", "rank", "number"]).drop_duplicates("peak").set_index("peak").number
            a.loc[number.index, "feature"] = np.where(number == 1, "1st ", "Other ") + kind.capitalize()
        else:
            a.loc[a[kind], "feature"] = {"five_prime_utr": "5' UTR", "three_prime_utr": "3' UTR", "downstream": "Downstream (<=300)"}[kind]
    a["feature"] = a.feature.fillna("Distal Intergenic")
    for far, label in [(3000, "2-3kb"), (2000, "1-2kb"), (1000, "<=1kb")]:
        a.loc[a.distance.abs() <= far, "feature"] = f"Promoter ({label})"
    return a


annotated = {n: annotate(n) for n in names}
wt1 = annotated["WT1"]
print(f"WT1: {len(wt1)} of {len(samples['WT1'])} peaks annotated")

# Count the features.
features = ["Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)", "5' UTR", "3' UTR", "1st Exon", "Other Exon", "1st Intron", "Other Intron", "Downstream (<=300)", "Distal Intergenic"]
shares = pd.DataFrame({n: 100 * a.feature.value_counts().reindex(features, fill_value=0) / len(a) for n, a in annotated.items()})
for f, x in shares.WT1.items():
    print(f"{f} {round(x, 2):g}%")

# Draw the features as a pie.
colours = ["#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a", "#ffff99"]
# The pie takes the left of the figure: the legend needs room for whatever font the reader's browser has.
fig, ax = plt.subplots(figsize=(8, 5))
ax.set_position([0.01, 0.1, 0.55, 0.8])
slices = ax.pie(shares.WT1, colors=colours, wedgeprops={"edgecolor": "black", "linewidth": 0.7})[0]
ax.legend(slices, [f"{f} ({round(x, 2):g}%)" for f, x in shares.WT1.items()], loc="center left", bbox_to_anchor=(1, 0.5), frameon=False, fontsize=9)
fig.savefig("pie.svg")


def bars(table, palette, file, title, xlabel, negative=None):
    """Each column of the table as a bar of its rows; those of `negative` go to the left."""
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    for part, sign in [(table, 1)] + ([(negative, -1)] if negative is not None else []):
        at = np.zeros(part.shape[1])
        for (label, row), colour in zip(part.iterrows(), palette):
            ax.barh(range(part.shape[1]), sign * row, 0.9, sign * at, color=colour, label=label if sign == 1 else None)
            at += row
    ax.set(title=title, xlabel=xlabel)
    ax.set_yticks(range(table.shape[1]), table.columns if table.shape[1] > 1 else [""])
    ax.invert_yaxis()
    if negative is not None:
        ax.axvline(0, color="black", linewidth=1)
        ax.set_xticks(range(-50, 51, 10), ["TSS" if x == 0 else abs(x) for x in range(-50, 51, 10)])
    ax.legend(title="Feature", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    fig.savefig(file)


# Draw them as a bar.
bars(shares[["WT1"]], colours, "features.svg", "Feature Distribution", "Percentage(%)")

# Draw which features a peak has at once.
several = wt1.assign(genic=wt1.exon | wt1.intron, promoter=wt1.distance.abs() <= 3000)
past_end = np.where(wt1.gene_strand == "-", wt1.gene_start - wt1.end, wt1.start - wt1.gene_end)
several["downstream"] = (past_end > 0) & (past_end < 300)
several["intergenic"] = ~several.genic
several["distal"] = several.intergenic & ~several.promoter & ~several.downstream
sets = ["genic", "intergenic", "promoter", "five_prime_utr", "three_prime_utr", "exon", "intron", "downstream", "distal"]
kinds_of = several[sets].value_counts()
together = pd.DataFrame({"combination": ["&".join(s for s, has in zip(sets, k) if has) for k in kinds_of.index], "count": kinds_of.to_numpy()})
for c, n in together.head(3).itertuples(index=False):
    print(c, n)
top = together.head(20)
sizes = several[sets].sum().sort_values(ascending=False)
fig, (above, below) = plt.subplots(2, 1, figsize=(9, 5), sharex=True, height_ratios=[2, 1], layout="constrained")
above.bar(range(len(top)), top["count"], color="#595959")
above.set_ylabel("Intersection size")
for x, c in enumerate(top.combination):
    rows = [list(sizes.index).index(s) for s in c.split("&")]
    below.scatter([x] * len(sizes), range(len(sizes)), color="#dddddd", s=25)
    below.plot([x] * len(rows), sorted(rows), "o-", color="black", markersize=5)
below.set_yticks(range(len(sizes)), sizes.index)
below.set_xticks([])
below.invert_yaxis()
fig.savefig("together.svg")

# Draw how far the peaks are from the start of a gene.
# A peak over the start itself counts half on each side.
bins = ["0-1 kb", "1-3 kb", "3-5 kb", "5-10 kb", "10-100 kb", ">100 kb"]
sides = {"upstream": {}, "downstream": {}}
for n, a in annotated.items():
    bin = pd.cut(a.distance.abs(), [0, 1000, 3000, 5000, 10000, 100000, np.inf], labels=bins, include_lowest=True)
    count = lambda rows: bin[rows].value_counts().reindex(bins)
    for side, rows in [("upstream", a.distance < 0), ("downstream", a.distance > 0)]:
        sides[side][n] = 100 * (count(rows) + count(a.distance == 0) / 2) / len(a)
upstream, following = pd.DataFrame(sides["upstream"]), pd.DataFrame(sides["downstream"])
distance_colours = ["#9ecae1", "#3182bd", "#c7a76c", "#86b875", "#39beb1", "#cd99d8"]
about = ("Distribution of transcription factor-binding loci relative to TSS", "Binding sites (%) (5'->3')")
bars(following[["WT1"]], distance_colours, "distance.svg", *about, upstream[["WT1"]])
near = [f"{x:.1f}" for x in (upstream + following).loc["0-1 kb"]]
print(f"within 1 kb of a start: WT {' '.join(near[:3])}, cKO {' '.join(near[3:])}")

# Compare the six samples.
bars(shares, colours, "features_all.svg", "Feature Distribution", "Percentage(%)")
bars(following, distance_colours, "distance_all.svg", *about, upstream)

# Count the peaks around the start of every gene.
genes = of_genes.groupby("gene").agg(chrom=("chrom", "first"), strand=("strand", "first"), start=("start", "min"), end=("end", "max"), chroms=("chrom", "nunique"), strands=("strand", "nunique"))
genes = genes[(genes.chroms == 1) & (genes.strands == 1)]
tss = np.where(genes.strand == "-", genes.end, genes.start)
promoters = genes.assign(start=tss - 2000, end=tss + 2000)[["chrom", "start", "end", "strand"]].drop_duplicates(ignore_index=True)
print(f"promoters {len(promoters)}")


def tags(peaks):
    """A row for each promoter with a peak, a column for each base from 2 kb before the start: is a peak over it?"""
    at_peak, at_window = overlapping(peaks, promoters)
    start = promoters.start.to_numpy()[at_window]
    low = np.maximum(peaks.start.to_numpy()[at_peak] - start, 0)
    high = np.minimum(peaks.end.to_numpy()[at_peak] - start, 4000)
    minus = promoters.strand.to_numpy()[at_window] == "-"
    low, high = np.where(minus, 4000 - high, low), np.where(minus, 4000 - low, high)
    rows, row = np.unique(at_window, return_inverse=True)
    steps = np.zeros((len(rows), 4002), dtype=np.int8)
    np.add.at(steps, (row, low), 1)
    np.add.at(steps, (row, high + 1), -1)
    return np.cumsum(steps, axis=1, dtype=np.int8)[:, :4001]


matrix = {n: tags(p) for n, p in samples.items()}
place = np.arange(-2000, 2001)
random = np.random.default_rng(1)


def band(m, again):
    """The middle 95% of the profile when the promoters are drawn again, with replacement."""
    weights = random.multinomial(len(m), np.full(len(m), 1 / len(m)), size=again).astype(np.float32)
    profiles = weights @ m.astype(np.float32)
    return np.percentile(profiles / profiles.sum(axis=1, keepdims=True), [2.5, 97.5], axis=0)


def frame(ax):
    ax.axvline(0, color="black", linestyle=(0, (8, 4)), linewidth=1)
    ax.set_xticks([-2000, -1000, 0, 1000, 2000], ["-2000bp", "-1000bp", "TSS", "1000bp", "2000bp"])
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))


profiles = pd.DataFrame({n: m.sum(axis=0) / m.sum() for n, m in matrix.items()}, index=pd.Index(place, name="pos"))

# Draw the average profile.
fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
ax.fill_between(place, *band(matrix["WT1"], 1000), color="#333333", alpha=0.2, linewidth=0)
ax.plot(place, profiles.WT1, color="black")
frame(ax)
ax.set(xlabel="Genomic Region (5'->3')", ylabel="Read Count Frequency")
fig.savefig("profile.svg")


# Draw every promoter as a row.
def heatmaps(names, file, size):
    shades = LinearSegmentedColormap.from_list("shades", ["#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7", "#FDDBC7", "#EF8A62", "#B2182B"])
    fig, axes = plt.subplots(1, len(names), figsize=size, layout="constrained", squeeze=False)
    for ax, n in zip(axes[0], names):
        m = matrix[n]
        m = m[np.argsort(-m.sum(axis=1, dtype=int), kind="stable")]
        rows = np.array([part.mean(axis=0) for part in np.array_split(m, 800)])
        picture = ax.imshow(rows, cmap=shades, vmin=0, vmax=1, aspect="auto", extent=(-2000, 2000, 0, 1), interpolation="antialiased")
        ax.set(yticks=[], title=n if len(names) > 1 else "")
    fig.colorbar(picture, ax=axes, label="values", shrink=0.4)
    fig.savefig(file, dpi=100)


heatmaps(["WT1"], "heatmap.png", (7, 5))

# Compare the profiles of the six samples.
fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
for n, colour in zip(names, colours):
    ax.plot(place, profiles[n], color=colour, label=n)
frame(ax)
ax.set(xlabel="Genomic Region (5'->3')", ylabel="Peak Count Frequency")
ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
fig.savefig("profiles.svg")
fig, axes = plt.subplots(6, 1, figsize=(7, 10), sharex=True, layout="constrained")
for ax, n, colour in zip(axes, names, colours):
    ax.fill_between(place, *band(matrix[n], 500), color=colour, alpha=0.2, linewidth=0)
    ax.plot(place, profiles[n], color=colour)
    frame(ax)
    ax.text(1.02, 0.5, n, transform=ax.transAxes, rotation=270, va="center")
fig.supxlabel("Genomic Region (5'->3')")
fig.supylabel("Peak Count Frequency")
fig.savefig("profiles_apart.svg")
heatmaps(names, "heatmaps.png", (15, 5))
print("peaks over the start itself:", ", ".join(f"{n} {m[:, 2000].sum()}" for n, m in matrix.items()))

# Save the results.
wt1 = wt1.merge(symbols, on="gene", how="left")
wt1[["peak", "feature", "distance", "gene", "symbol"]].to_csv("annotated.csv", index=False, lineterminator="\n")


def long(table, key):
    rows = [(key(n, i), x) for n in names for i, x in table[n].items()]
    return pd.DataFrame(rows, columns=["key", "percent"])


long(shares, lambda n, f: f"{n} {f}").to_csv("features.csv", index=False, lineterminator="\n")
pd.concat([long(upstream, lambda n, b: f"{n} upstream {b}"), long(following, lambda n, b: f"{n} downstream {b}")]).to_csv("distances.csv", index=False, lineterminator="\n")
together.to_csv("combinations.csv", index=False, lineterminator="\n")
profiles.to_csv("profiles.csv", lineterminator="\n")
print(f"saved annotated.csv ({len(wt1)} peaks), features.csv, distances.csv, combinations.csv and profiles.csv")
