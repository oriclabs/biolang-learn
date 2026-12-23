"""The same questions with sqlite3, NumPy, pandas, SciPy, networkx and matplotlib, written by us: Biopython reads
no gene models and has no annotation of peaks and no test of gene sets."""
import dataclasses
import shutil
import sqlite3
import tarfile
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import rdata
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from scipy.stats import false_discovery_control, hypergeom

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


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


# Read the sites and what became of them.
place = parts("data/dbObj.rds", ["peaks"])["peaks"][0]
listed = lambda file: set(map(tuple, pd.read_csv(file, sep="\t", header=None, usecols=[0, 1]).itertuples(index=False)))
up, down = listed("data/cKO_enriched.bed"), listed("data/WT_enriched.bed")
places = pd.DataFrame({"chrom": place["Chr"].astype(str), "start": place["Start"].astype(int), "end": place["End"].astype(int)}).reset_index(drop=True)
places["change"] = ["up" if s in up else "down" if s in down else "same" for s in zip(places.chrom, places.start)]
print(f"{len(places)} sites: {(places.change == 'up').sum()} stronger in cKO, {(places.change == 'down').sum()} weaker")

# Name the nearest gene of every site.
txdb = unpack("data/TxDb.Mmusculus.UCSC.mm10.knownGene_3.10.0.tar.gz", "TxDb.Mmusculus.UCSC.mm10.knownGene/inst/extdata/TxDb.Mmusculus.UCSC.mm10.knownGene.sqlite")
org = unpack("data/org.Mm.eg.db_3.22.0.tar.gz", "org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite")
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


annotated = annotate(places.sort_values(["chrom", "start"]))
universe = set(annotated.gene)
print(f"{len(annotated)} sites annotated, {len(universe)} genes")

# Draw where the sites lie.
groups = {"all": annotated, "changed": annotated[annotated.change != "same"], "up": annotated[annotated.change == "up"], "down": annotated[annotated.change == "down"]}
titles = {"all": "", "changed": " in significant peaks", "up": " in upregulated peaks", "down": " in downregulated peaks"}
features = ["Promoter (<=1kb)", "Promoter (1-2kb)", "Promoter (2-3kb)", "5' UTR", "3' UTR", "1st Exon", "Other Exon", "1st Intron", "Other Intron", "Downstream (<=300)", "Distal Intergenic"]
shares = pd.DataFrame({n: 100 * a.feature.value_counts().reindex(features, fill_value=0) / len(a) for n, a in groups.items()})
colours = ["#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a", "#ffff99"]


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
        ax.set_xticks(range(-70, 71, 10), ["TSS" if x == 0 else abs(x) for x in range(-70, 71, 10)])
    ax.legend(title="Feature", loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    fig.savefig(file)


for n in groups:
    bars(shares[[n]], colours, f"features_{n}.svg", "Feature Distribution" if n == "all" else f"Feature distribution{titles[n]}", "Percentage(%)")

# Draw how far the sites are from the start of a gene.
# A site over the start itself counts half on each side.
bins = ["0-1 kb", "1-3 kb", "3-5 kb", "5-10 kb", "10-100 kb", ">100 kb"]
sides = {"upstream": {}, "downstream": {}}
for n, a in groups.items():
    bin = pd.cut(a.distance.abs(), [0, 1000, 3000, 5000, 10000, 100000, np.inf], labels=bins, include_lowest=True)
    count = lambda rows: bin[rows].value_counts().reindex(bins)
    for side, rows in [("upstream", a.distance < 0), ("downstream", a.distance > 0)]:
        sides[side][n] = 100 * (count(rows) + count(a.distance == 0) / 2) / len(a)
upstream, following = pd.DataFrame(sides["upstream"]), pd.DataFrame(sides["downstream"])
distance_colours = ["#9ecae1", "#3182bd", "#c7a76c", "#86b875", "#39beb1", "#cd99d8"]
for n in groups:
    bars(following[[n]], distance_colours, f"distance_{n}.svg", "Distribution of transcription factor-binding loci\nrelative to TSS" + titles[n], "Binding sites (%) (5'->3')", upstream[[n]])


def long(table, key):
    rows = [(key(n, i), x) for n in groups for i, x in table[n].items()]
    return pd.DataFrame(rows, columns=["key", "percent"])


found = long(shares, lambda n, f: f"{n} {f}")
found[found.percent > 0].to_csv("features.csv", index=False, lineterminator="\n")
pd.concat([long(upstream, lambda n, b: f"{n} upstream {b}"), long(following, lambda n, b: f"{n} downstream {b}")]).to_csv("distances.csv", index=False, lineterminator="\n")

# Test which processes the genes near the stronger sites belong to.
org = unpack("data/org.Mm.eg.db_3.22.0.tar.gz", "org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite")
ontology = unpack("data/GO.db_3.22.0.tar.gz", "GO.db/inst/extdata/GO.sqlite")
names = dict(ontology.execute("SELECT go_id, term FROM go_term"))
sets = {}
for part in ["BP", "CC", "MF"]:
    sets[part] = {}
    for term, gene in org.execute(f"SELECT DISTINCT go_id, gene_id FROM go_{part.lower()}_all JOIN genes USING (_id)"):
        sets[part].setdefault(term, set()).add(gene)


def over(genes, limit, qlimit):
    """clusterProfiler's test of each part of the ontology: sets of 10 to 500 genes, BH, and Storey's q-value with lambda 0.05."""
    tables = []
    for part, terms in sets.items():
        known = set().union(*terms.values())
        query, background = set(genes) & known, universe & known
        rows = []
        for term, members in terms.items():
            inside = members & background
            if members & query and 10 <= len(inside) <= 500:
                hits = inside & query
                p = hypergeom.sf(len(hits) - 1, len(background), len(inside), len(query))
                rows.append((term, part, names.get(term), f"{len(hits)}/{len(query)}", f"{len(inside)}/{len(background)}", p, len(hits), hits))
        t = pd.DataFrame(rows, columns=["ID", "ONTOLOGY", "Description", "GeneRatio", "BgRatio", "pvalue", "Count", "genes"])
        t["p.adjust"] = false_discovery_control(t.pvalue)
        t["qvalue"] = min(1, (t.pvalue >= 0.05).mean() / 0.95) * t["p.adjust"]
        tables.append(t[(t["p.adjust"] <= limit) & (t.qvalue <= qlimit)].sort_values(["pvalue", "ID"]))
    return pd.concat(tables, ignore_index=True)


KEEP = ["ID", "ONTOLOGY", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count"]
genes_up = set(groups["up"].gene)
stronger = over(genes_up, 0.05, 0.05)
print(f"stronger: {len(genes_up)} genes, {len(stronger)} terms")
print(stronger[["ONTOLOGY", "Description", "GeneRatio", "BgRatio", "p.adjust"]].head(10).to_string(index=False))
stronger[KEEP].to_csv("stronger.csv", index=False, lineterminator="\n")

# Draw the terms.
RED_BLUE = LinearSegmentedColormap.from_list("p", ["#e06663", "#327eba"])


def dots(terms, file):
    """The first ten of the table, as enrichplot takes them, in the order of their ratios."""
    top = terms.head(10).assign(ratio=lambda d: d.GeneRatio.map(lambda r: int(r.split("/")[0]) / int(r.split("/")[1])))
    top = top.sort_values("ratio", ascending=False, kind="stable")[::-1]
    fig, ax = plt.subplots(figsize=(8, 6), layout="constrained")
    points = ax.scatter(top.ratio, top.Description, s=top.Count * 8, c=top["p.adjust"], cmap=RED_BLUE, norm=LogNorm(), edgecolors="black")
    fig.colorbar(points, ax=ax, shrink=0.4, label="p.adjust")
    ax.legend(*points.legend_elements("sizes", num=4, func=lambda s: s / 8), title="Count", loc="lower right")
    ax.set_xlabel("GeneRatio")
    ax.grid(alpha=0.3)
    fig.savefig(file)


def network(terms, file):
    top = terms.sort_values("p.adjust", kind="stable").head(30)
    links = [(a.Description, b.Description, len(a.genes & b.genes) / len(a.genes | b.genes)) for a, b in combinations(top.itertuples(), 2)]
    links = [l for l in links if l[2] >= 0.2]
    graph = nx.Graph()
    graph.add_nodes_from(top.Description)
    graph.add_weighted_edges_from(links)
    at = {}
    groups = sorted(nx.connected_components(graph), key=lambda g: (-len(g), sorted(g)))
    for n, group in enumerate(groups):  # each group of terms gets a place of its own, three in a row
        middle = (n % 3 * 4, -(n // 3) * 2.5)
        at |= nx.spring_layout(graph.subgraph(sorted(group)), seed=1, weight=None, k=1, center=middle) if len(group) > 1 else dict.fromkeys(group, middle)
    fig, ax = plt.subplots(figsize=(9, 8))
    nx.draw_networkx_edges(graph, at, ax=ax, edge_color="#BEBEBE")
    points = nx.draw_networkx_nodes(graph, at, ax=ax, node_size=top.Count * 10, node_color=top["p.adjust"], cmap=RED_BLUE)
    nx.draw_networkx_labels(graph, at, ax=ax, font_size=7, verticalalignment="bottom", clip_on=False)
    fig.colorbar(points, ax=ax, shrink=0.3, label="p.adjust")
    ax.margins(0.12)
    ax.axis("off")
    fig.savefig(file)
    return links


dots(stronger, "dotplot_up.svg")
links = [("up", *l) for l in network(stronger, "network_up.svg")]

# Ask the same of the weaker sites.
genes_down = set(groups["down"].gene)
print(f"weaker: {len(genes_down)} genes, {len(over(genes_down, 0.05, 0.05))} terms at 0.05")
weaker = over(genes_down, 0.1, 0.2)
print(f"weaker: {len(weaker)} terms at 0.1")
print(weaker[["ONTOLOGY", "Description", "GeneRatio", "BgRatio", "p.adjust"]].head(10).to_string(index=False))
weaker[KEEP].to_csv("weaker.csv", index=False, lineterminator="\n")
dots(weaker, "dotplot_down.svg")
links += [("down", *l) for l in network(weaker, "network_down.svg")]
pd.DataFrame({"pair": [f"{side} {' - '.join(sorted([a, b]))}" for side, a, b, _ in links], "weight": [l[3] for l in links]}).to_csv("links.csv", index=False, lineterminator="\n")

# Ask what sites drawn by chance would find.
# A gene with many sites is hit more easily. With n of all N sites drawn, a gene that has m of them is missed with
# the chance pmf(0, N, m, n); the genes of a term that are hit are the sum of the chances not to be missed.
sites_of = annotated.gene.value_counts()


def by_chance(terms, changed, side):
    everything, drawn, rows = len(annotated), len(changed), []
    for r in terms.itertuples():
        hit = sites_of[sites_of.index.isin(sets[r.ONTOLOGY][r.ID])]
        found = changed.gene.isin(hit.index).sum()
        inside, background = map(int, r.BgRatio.split("/"))
        rows.append((f"{side} {r.Description}", r.Count, int(r.GeneRatio.split("/")[1]) * inside / background,
                     (1 - hypergeom.pmf(0, everything, hit.to_numpy(), drawn)).sum(), hit.mean(),
                     hypergeom.sf(found - 1, everything, hit.sum(), drawn)))
    return pd.DataFrame(rows, columns=["term", "found", "by_genes", "by_sites", "sites_per_gene", "p_sites"])


chance = pd.concat([by_chance(stronger, groups["up"], "up"), by_chance(weaker, groups["down"], "down")])
print(f"sites for each gene: {sites_of.mean():.1f}")
print(chance.to_string(index=False))
chance.to_csv("chance.csv", index=False, lineterminator="\n")
