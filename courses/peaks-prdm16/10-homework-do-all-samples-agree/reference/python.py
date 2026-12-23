"""The same questions with PyDESeq2, sqlite3, NumPy, pandas, SciPy and matplotlib, written by us: Biopython has no
statistics for counts and no annotation of peaks."""
import dataclasses
import shutil
import sqlite3
import tarfile
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.stats import false_discovery_control, fisher_exact, mannwhitneyu

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})
warnings.filterwarnings("ignore")


def unpack(archive, member):
    """The SQLite file of a Bioconductor package."""
    file = Path("data") / Path(member).name
    if not file.exists():
        with tarfile.open(archive) as t, t.extractfile(member) as source, open(file, "wb") as to:
            shutil.copyfileobj(source, to)
    return sqlite3.connect(f"file:{file.as_posix()}?mode=ro", uri=True)


def parts(path, wanted):
    """Some parts of a list in an RDS file: rdata cannot turn every part of a DiffBind object into Python."""
    parsed = rdata.parser.parse_file(path, extension=".rds")
    names = rdata.conversion.convert(dataclasses.replace(parsed, object=parsed.object.attributes.value[0]))
    found = dict(zip(names, parsed.object.value))
    return {name: rdata.conversion.convert(dataclasses.replace(parsed, object=found[name])) for name in wanted}


# Read the reads at every site.
db = parts("data/dbObj.rds", ["peaks", "class", "samples"])
samples = list(db["samples"]["SampleID"])
# rdata gives this matrix as one long list, sample after sample; the eighth value of each holds its reads.
reads = np.array(db["class"]).reshape(len(samples), -1)[:, 7].astype(float)
factors = reads / reads.mean()
place = db["peaks"][0]
site = [f"{c}:{int(s)}-{int(e)}" for c, s, e in zip(place["Chr"], place["Start"], place["End"])]
counts = np.column_stack([np.maximum(np.asarray(p["Reads"], float) - np.asarray(p["cReads"], float), 0) for p in db["peaks"]])
print(f"{len(site)} sites in {len(samples)} samples")

# Look at the three sites in all six samples.
asked = ["chr13:64400764-64401164", "chr1:131492210-131492610", "chr7:130677389-130677789"]
at = [site.index(a) for a in asked]
scaled = counts[at] / factors
fig, axes = plt.subplots(1, 3, figsize=(9, 4), sharey=True, layout="constrained")
for ax, a, row in zip(axes, asked, scaled):
    print(f"{a}: " + ", ".join(f"{s} {r:.0f}" for s, r in zip(samples, row)))
    ax.bar([s.replace("_REP", " ") for s in samples], row, color=["#0000B2" if s.startswith("WT") else "#FF8C00" for s in samples])
    ax.set_title(a, fontsize=9)
    ax.tick_params(axis="x", labelsize=8)
axes[0].set_ylabel("Reads, less the control")
fig.savefig("three_sites.svg")

# Test them.
kept = counts.sum(axis=1) > 0
meta = pd.DataFrame({"condition": [s.split("_")[0] for s in samples]}, index=samples)
dds = DeseqDataSet(counts=pd.DataFrame(counts[kept].T.astype(int), index=samples), metadata=meta, design="~condition", refit_cooks=False, inference=DefaultInference(n_cpus=1), quiet=True)
dds.fit_size_factors()
dds.obs["size_factors"] = factors
dds.fit_genewise_dispersions()
dds.fit_dispersion_trend()
dds.fit_dispersion_prior()
dds.fit_MAP_dispersions()
dds.fit_LFC()
stats = DeseqStats(dds, contrast=["condition", "cKO", "WT"], cooks_filter=False, independent_filter=False, quiet=True)
stats.summary()
pvalue = np.ones(len(site))
pvalue[kept] = stats.results_df["pvalue"].fillna(1)
fdr = false_discovery_control(pvalue)
group = np.array([s.split("_")[0] for s in samples])
judged = pd.DataFrame({"site": asked, "times": scaled[:, group == "cKO"].mean(axis=1) / scaled[:, group == "WT"].mean(axis=1), "pvalue": pvalue[at], "fdr": fdr[at]})
for j in judged.itertuples():
    print(f"{j.site}: cKO over WT {j.times:.2f}, p-value {j.pvalue:.1e}, FDR {j.fdr:.4f}")

# See how many sites lie near the limit.
limits = pd.DataFrame([{"range": f"{a} to {b}", "sites": int(((fdr <= b) & ((fdr > a) | (a == 0))).sum())}
                       for a, b in [(0, 0.01), (0.01, 0.04), (0.04, 0.05), (0.05, 0.06), (0.06, 0.1)]])
for l in limits.itertuples():
    print(f"FDR {l.range}: {l.sites} sites")

# Name the kind of place of every changed site.
changed = pd.concat([pd.read_csv(f"data/{file}_enriched.bed", sep="\t", header=None, names=["chrom", "start", "end"]).assign(change=name)
                     for file, name in (("cKO", "up"), ("WT", "down"))])
txdb = unpack("data/TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz", "TxDb.Mmusculus.UCSC.mm10.knownGene/inst/extdata/TxDb.Mmusculus.UCSC.mm10.knownGene.sqlite")
tx = pd.read_sql("""SELECT _tx_id AS id, tx_chrom AS chrom, tx_start AS start, tx_end AS end, tx_strand AS strand, gene_id AS gene
                    FROM transcript LEFT JOIN gene USING (_tx_id) ORDER BY id""", txdb)
pieces = """SELECT _tx_id AS id, exon_rank AS number, exon_start AS start, exon_end AS end, cds_start, cds_end
            FROM splicing JOIN exon USING (_exon_id) LEFT JOIN cds USING (_cds_id) ORDER BY id, number"""
exons = pd.read_sql(pieces, txdb).merge(tx[["id", "chrom", "strand", "gene"]], on="id")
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


def annotate(peaks):
    a = nearest(peaks)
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


annotated = annotate(changed.sort_values(["chrom", "start"]))
kind = annotated.feature.str.replace(r"(Promoter|Downstream).*", r"\1", regex=True).str.replace(r".* Exon", "Exon", regex=True)
is_up = annotated.change == "up"
print(f"{is_up.sum()} sites stronger in cKO, {(~is_up).sum()} weaker")

# Test the difference between the two lists.
rows = []
for k in ["Promoter", "5' UTR", "3' UTR", "Exon", "1st Intron", "Other Intron", "Downstream", "Distal Intergenic"]:
    u, d = int((is_up & (kind == k)).sum()), int((~is_up & (kind == k)).sum())
    n, m = int(is_up.sum()), int((~is_up).sum())
    rows.append({"place": k, "up": u, "down": d, "up_percent": 100 * u / n, "down_percent": 100 * d / m,
                 "pvalue": fisher_exact([[u, n - u], [d, m - d]]).pvalue})
places = pd.DataFrame(rows)
for p in places.itertuples():
    print(f"{p.place}: {p.up} up ({p.up_percent:.1f}%), {p.down} down ({p.down_percent:.1f}%), p-value {p.pvalue:.1e}")
away = annotated.distance.abs()
distances = pd.DataFrame([{"measure": "distance", "up": away[is_up].median(), "down": away[~is_up].median(),
                           "pvalue": mannwhitneyu(away[is_up], away[~is_up], method="asymptotic").pvalue}])
for d in distances.itertuples():
    print(f"median distance to a start: {d.up:.0f} up, {d.down:.0f} down, p-value {d.pvalue:.1e}")

# Save the results.
pd.DataFrame({"key": [f"{a} {s}" for a in asked for s in samples], "reads": scaled.ravel()}).to_csv("reads.csv", index=False)
judged.to_csv("judged.csv", index=False)
limits.to_csv("limits.csv", index=False)
places.to_csv("places.csv", index=False)
distances.to_csv("distances.csv", index=False)
print("saved reads.csv judged.csv limits.csv places.csv distances.csv")
