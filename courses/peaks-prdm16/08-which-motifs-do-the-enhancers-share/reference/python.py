"""The regions, the count of the words and the comparison of the course's motif with pandas, NumPy and memelite, a free
version of Tomtom. The search itself is not repeated: no free Python package finds enriched motifs as STREME does."""
import gzip
import json
import shutil
import sqlite3
import tarfile
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from memelite import tomtom
from memelite.io import read_meme

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})

# Find the regions that at least two replicates share.
peaks = pd.concat(pd.read_csv(f"data/WT_H3K27ac_ChIPseq_REP{k}_peaks.narrowPeak", sep="\t", header=None, usecols=[0, 1, 2],
                              names=["chrom", "start", "end"]).assign(rep=k) for k in (1, 2, 3))
regions = []
for chrom, one in peaks.sort_values(["chrom", "start", "end"], kind="stable").groupby("chrom", sort=False):
    start = end = None
    members = set()
    for s, e, k in zip(one.start, one.end, one.rep):
        if start is not None and s <= end:
            end = max(end, e)
            members.add(k)
            continue
        if start is not None:
            regions.append((chrom, start, end, len(members)))
        start, end, members = s, e, {k}
    regions.append((chrom, start, end, len(members)))
shared = pd.DataFrame(regions, columns=["chrom", "start", "end", "n"]).query("n > 1").drop(columns="n")
short = shared[(shared.end - shared.start < 1000) & ~shared.chrom.str.contains("_")].reset_index(drop=True)
print(f"shared {len(shared)}, short ones on chromosomes {len(short)}")

# Leave out the promoters.
file = Path("data/TxDb.Mmusculus.UCSC.mm10.knownGene.sqlite")
if not file.exists():
    member = f"TxDb.Mmusculus.UCSC.mm10.knownGene/inst/extdata/{file.name}"
    with tarfile.open("data/TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz") as t, t.extractfile(member) as source, open(file, "wb") as to:
        shutil.copyfileobj(source, to)
genes = pd.read_sql("SELECT tx_chrom AS chrom, tx_start AS start, tx_end AS end, tx_strand AS strand FROM transcript JOIN gene USING (_tx_id)",
                    sqlite3.connect(f"file:{file.as_posix()}?mode=ro", uri=True))
genes["tss"] = np.where(genes.strand == "-", genes.end, genes.start)
far = np.zeros(len(short), dtype=bool)
for chrom, one in short.groupby("chrom"):
    tss = np.sort(genes.tss[genes.chrom == chrom].to_numpy())
    if len(tss) == 0:
        continue  # a chromosome without a gene has no nearest one
    # The first start of a gene that is not before the region, and the last that is.
    after = np.searchsorted(tss, one.start)
    ahead = np.where(after < len(tss), tss[np.minimum(after, len(tss) - 1)] - one.end, np.inf)
    behind = np.where(after > 0, one.start - tss[np.maximum(after - 1, 0)], np.inf)
    far[one.index] = (ahead > 3000) & (behind > 3000)
enhancers = short[far]
print(f"outside promoters {len(enhancers)}, {(enhancers.end - enhancers.start).sum()} bases")

# Read their sequences.
sequences = []
for chrom in ("chr1", "chr2", "chr3"):
    with gzip.open(f"data/{chrom}.fa.gz", "rt") as f:
        next(f)
        whole = f.read().replace("\n", "").upper()
    sequences += [whole[s:e] for s, e in zip(*enhancers.loc[enhancers.chrom == chrom, ["start", "end"]].to_numpy().T)]
print(f"sequences {len(sequences)}, {sum(map(len, sequences))} bases")

# Look for motifs that shuffled sequences do not have.
# memelite has no such search; STREME, in the other reference, has.

# Compare the motifs with those of known proteins.
# Without found motifs there is nothing to compare here. The course's motif is compared in the last step.

# Draw the motif above the proteins it fits.
# As above: the course's motif is drawn in the last step.


# Count the words of the E-box.
def shuffled(seq, rng):
    """The letters in a new order with the same words of three: another walk through the same pairs of letters."""
    ways = defaultdict(list)
    for i in range(len(seq) - 2):
        ways[seq[i:i + 2]].append(seq[i + 2])
    last_pair, last = seq[-2:], {}
    # A random tree of last steps towards the end (Wilson 1996) makes sure that the walk uses every step.
    done = {last_pair}
    for pair in list(ways):
        at = pair
        while at not in done:
            last[at] = int(rng.integers(len(ways[at])))
            at = at[1] + ways[at][last[at]]
        at = pair
        while at not in done:
            done.add(at)
            at = at[1] + ways[at][last[at]]
    for pair, steps in ways.items():
        end = [steps.pop(last[pair])] if pair != last_pair else []
        ways[pair] = [steps[i] for i in rng.permutation(len(steps))] + end
    out, used = list(seq[:2]), defaultdict(int)
    while len(out) < len(seq):
        pair = out[-2] + out[-1]
        out.append(ways[pair][used[pair]])
        used[pair] += 1
    return "".join(out)


rng = np.random.default_rng(0)
mixed = [shuffled(s, rng) for s in sequences]
boxes = ["CAGATG", "CAGCTG", "CAAATG", "CAACTG", "CAAGTG", "CACATG", "CAGGTG", "CACGTG", "CATATG", "CAATTG"]
turned = str.maketrans("ACGT", "TGCA")


def having(seqs, w):
    other = w.translate(turned)[::-1]
    return sum(w in s or other in s for s in seqs)


words = pd.DataFrame({"word": boxes, "regions": [having(sequences, w) for w in boxes], "shuffled": [having(mixed, w) for w in boxes]})
words["ratio"] = words.regions / words.shuffled
for r in words.itertuples():
    print(f"{r.word}: {r.regions} regions, {r.shuffled} shuffled, {r.ratio:.2f}")

# Find what fits other proteins of the cortex.
# This too needs the found motifs.

# Ask the same of the course's motif.
page = Path("data/STREME_Results.html").read_text(encoding="utf8")
report = json.JSONDecoder().raw_decode(page[page.index("var data = ") + len("var data = "):])[0]
theirs = next(m for m in report["motifs"] if m["id"] == "37-AGACAGATGG")
print(f"the course: {len(report['motifs'])} motifs, {theirs['id']} E-value {theirs['test_evalue']}, longest region {report['train_positives']['maxlen']}")
pwm = np.array(theirs["pwm"]).T
known = {name: np.asarray(m, dtype=float) for name, m in read_meme("data/HOCOMOCOv11_core_MOUSE_mono_meme_format.meme").items()}
# Every column by itself and not the nearest of a grid, which is memelite's faster way.
p, _, offset, overlap, strand = tomtom([pwm], list(known.values()), n_target_bins=None, n_median_bins=100_000)
fit = pd.DataFrame({"name": list(known), "p_value": p[0], "e_value": p[0] * len(known), "offset": offset[0].astype(int),
                    "overlap": overlap[0].astype(int), "strand": np.where(strand[0] == 1, "-", "+")}).sort_values("p_value", kind="stable")
print("it is like " + ", ".join(f"{r.name_.split('_')[0]} ({r.e_value:.2g})" for r in fit.head(8).rename(columns={"name": "name_"}).itertuples()))

COLOURS = {"A": "#4caf50", "C": "#2196f3", "G": "#ff9800", "T": "#f44336"}


def logo(ax, motif, title):
    """Each letter as high as its share of the information."""
    share = np.where(motif > 0, motif, 1)
    bits = 2 + (motif * np.log2(share)).sum(axis=0)
    for j in range(motif.shape[1]):
        bottom = 0
        for i in np.argsort(motif[:, j]):
            high = motif[i, j] * bits[j]
            if high > 0.005:
                path = TextPath((0, 0), "ACGT"[i], size=1, prop=FontProperties(family="Arial", weight="bold"))
                box = path.get_extents()
                place = Affine2D().translate(-box.x0, -box.y0).scale(0.92 / box.width, high / box.height).translate(j + 0.54, bottom)
                ax.add_patch(PathPatch(path, transform=place + ax.transData, color=COLOURS["ACGT"[i]], lw=0))
            bottom += high
    ax.set(xlim=(0.5, motif.shape[1] + 0.5), ylim=(0, 2), title=title, ylabel="bits", xticks=range(1, motif.shape[1] + 1))
    ax.spines[["top", "right"]].set_visible(False)


hits = fit[fit.name.str.split("_").str[0].isin(["NDF1", "ATOH1", "OLIG2"])]
first = min(0, -hits.offset.max())
rows, names = [(pwm, 0)], [f"The course: {theirs['id']}"]
for r in hits.itertuples(index=False):
    m = known[r.name]
    rows.append((m[::-1, ::-1] if r.strand == "-" else m, -r.offset))
    names.append(f"{r.name.split('_')[0]}, E-value {r.e_value:.2g}")
wide = max(m.shape[1] + at - first for m, at in rows)
fig, axes = plt.subplots(len(rows), 1, figsize=(7, 7.6), layout="constrained")
for ax, (m, at), title in zip(axes, rows, names):
    whole = np.full((4, wide), 0.25)
    whole[:, at - first:at - first + m.shape[1]] = m
    logo(ax, whole, title)
fig.savefig("course.svg", metadata={"Date": None})

# Save the results.
enhancers.assign(region=enhancers.chrom + ":" + enhancers.start.astype(str) + "-" + enhancers.end.astype(str))[["region", "chrom", "start", "end"]].to_csv("regions.csv", index=False)
fit.to_csv("course.csv", index=False)
words.to_csv("words.csv", index=False)
print(f"saved regions.csv ({len(enhancers)} regions), course.csv ({len(fit)} known motifs) and words.csv")
