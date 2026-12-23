"""The same questions in Python: PyDESeq2 for the genes that change, SciPy's hypergeometric test,
Bioconductor's annotation files read with sqlite3, and networkx and matplotlib for the figures.

Biopython has no RNA-seq tools and no test of gene sets, so there is no Biopython version.
"""
import os
import sqlite3
import tarfile
from itertools import combinations

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.stats import false_discovery_control, hypergeom

RED_BLUE = LinearSegmentedColormap.from_list("p", ["#e06663", "#327eba"])
FOLD = LinearSegmentedColormap.from_list("fold", ["#e06663", "white", "#327eba"])
KEEP = ["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count"]


def unpack(archive, member, file):
    """The SQLite database inside a Bioconductor annotation package."""
    if not os.path.exists(file):
        with tarfile.open(archive) as tar, open(file, "wb") as out:
            out.write(tar.extractfile(member).read())
    return sqlite3.connect(f"file:{file}?mode=ro", uri=True)


def over(genes, universe, sets, names):
    """clusterProfiler's test: sets of 10 to 500 tested genes, BH, and qvalue's q-value with lambda 0.05."""
    known = set().union(*sets.values())
    query, background = set(genes) & known, set(universe) & known
    rows = []
    for name, members in sets.items():
        if not members & query:
            continue
        inside = members & background
        if 10 <= len(inside) <= 500:
            hits = inside & query
            rows.append((name, names.get(name), f"{len(hits)}/{len(query)}", f"{len(inside)}/{len(background)}",
                         hypergeom.sf(len(hits) - 1, len(background), len(inside), len(query)), len(hits), hits))
    table = pd.DataFrame(rows, columns=["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "Count", "genes"])
    table["p.adjust"] = false_discovery_control(table["pvalue"])
    table["qvalue"] = min(1, (table["pvalue"] >= 0.05).mean() / 0.95) * table["p.adjust"]
    return table.sort_values(["pvalue", "ID"]).reset_index(drop=True)


def significant(table):
    return table[(table["p.adjust"] < 0.05) & (table["qvalue"] < 0.05)].reset_index(drop=True)


def draw_genes(rows, symbols, folds, file):
    """Each gene joined to the processes it is in, coloured by its change."""
    graph = nx.Graph((r.Description, symbols[g]) for r in rows.itertuples() for g in sorted(r.genes))
    processes = list(rows["Description"])
    genes = [n for n in graph if n not in set(processes)]
    at = nx.spring_layout(graph, seed=1, iterations=100)
    figure, axes = plt.subplots(figsize=(12, 14))
    nx.draw_networkx_edges(graph, at, ax=axes, edge_color="#BEBEBE", width=0.5)
    nx.draw_networkx_nodes(graph, at, processes, ax=axes, node_color="#E5C494", node_size=rows["Count"])
    dots = nx.draw_networkx_nodes(graph, at, genes, ax=axes, node_color=[folds[g] for g in genes], cmap=FOLD,
                                  vmin=-2, vmax=2, node_size=25)
    nx.draw_networkx_labels(graph, at, {g: g for g in genes}, ax=axes, font_size=5)
    nx.draw_networkx_labels(graph, at, {p: p for p in processes}, ax=axes, font_size=11)
    figure.colorbar(dots, ax=axes, shrink=0.2, label="fold change")
    axes.axis("off")
    figure.savefig(file, dpi=100)
    plt.close(figure)
    return graph, genes


if __name__ == "__main__":
    # Get the tested genes and their identifiers.
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3}, index=counts.columns)
    inference = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group", quiet=True, inference=inference)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["group", "overexpression", "control"], alpha=0.05, quiet=True, inference=inference)
    stats.summary()
    results = stats.results_df.dropna(subset=["padj"])
    lines = pd.read_csv("data/Homo_sapiens.GRCh37.75.gtf.gz", sep="\t", comment="#", header=None, usecols=[0, 2, 8],
                        names=["chrom", "type", "attributes"], dtype=str)
    lines = lines[(lines["type"] == "gene") & lines["chrom"].isin([str(n) for n in range(1, 23)] + ["X", "Y", "MT"])]
    ids = lines["attributes"].str.extract(r'gene_id "(?P<ensembl>[^"]*)".*gene_name "(?P<gene>[^"]*)"').drop_duplicates("gene")
    tested = results.rename_axis("gene").reset_index().merge(ids, on="gene")
    changed = tested[tested["padj"] < 0.05]
    print(f"tested genes: {len(results)}, with an identifier: {len(tested)}, changed: {len(changed)}")

    # Get the gene sets.
    human = unpack("data/org.Hs.eg.db_3.22.0.tar.gz", "org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite", "data/org.Hs.eg.sqlite")
    ontology = unpack("data/GO.db_3.22.0.tar.gz", "GO.db/inst/extdata/GO.sqlite", "data/GO.sqlite")
    sets = {}
    for process, gene in human.execute("SELECT DISTINCT go_id, ensembl_id FROM go_bp_all JOIN ensembl USING (_id)"):
        sets.setdefault(process, set()).add(gene)
    names = dict(ontology.execute("SELECT go_id, term FROM go_term WHERE ontology = 'BP'"))
    print(f"processes: {len(sets)}, genes in them: {len(set().union(*sets.values()))}")

    # Test every process.
    everything = over(changed["ensembl"], tested["ensembl"], sets, names)
    found = significant(everything)
    print(f"processes tested: {len(everything)}, over-represented: {len(found)}")
    print(found[["Description", "GeneRatio", "BgRatio", "p.adjust"]].head(8).to_string(index=False))

    # Test the genes that go up and those that go down.
    one_way = []
    for way, genes in [("up", changed[changed["log2FoldChange"] > 0]), ("down", changed[changed["log2FoldChange"] < 0])]:
        t = significant(over(genes["ensembl"], tested["ensembl"], sets, names))
        print(f"over-represented among the {len(genes)} that go {way}: {len(t)}")
        print(f"top of {way}: {', '.join(t['Description'].head(5))}")
        one_way.append(t[KEEP].assign(key=way + " " + t["ID"]))

    # Draw the processes as dots.
    dots = found.assign(ratio=found["GeneRatio"].map(lambda r: int(r.split("/")[0]) / int(r.split("/")[1])))
    dots = dots.sort_values("ratio", ascending=False, kind="stable")[::-1]
    figure, axes = plt.subplots(figsize=(8, 14))
    points = axes.scatter(dots["ratio"], dots["Description"], s=dots["Count"], c=dots["p.adjust"], cmap=RED_BLUE,
                          norm=LogNorm(), edgecolors="black")
    figure.colorbar(points, ax=axes, shrink=0.3, label="p.adjust")
    axes.set_xlabel("GeneRatio")
    axes.grid(alpha=0.3)
    figure.tight_layout()
    figure.savefig("dotplot.svg")
    plt.close(figure)

    # Draw which processes share genes.
    links = [(a.Description, b.Description, len(a.genes & b.genes) / len(a.genes | b.genes))
             for a, b in combinations(found.itertuples(), 2)]
    links = [link for link in links if link[2] >= 0.2]
    print(f"pairs that share genes: {len(links)}")
    graph = nx.Graph()
    graph.add_nodes_from(found["Description"])
    graph.add_weighted_edges_from(links)
    at = nx.spring_layout(graph, seed=1, k=1.2, iterations=300)
    figure, axes = plt.subplots(figsize=(12, 14))
    nx.draw_networkx_edges(graph, at, ax=axes, edge_color="#BEBEBE")
    points = nx.draw_networkx_nodes(graph, at, ax=axes, node_size=found["Count"] * 2, node_color=found["p.adjust"], cmap=RED_BLUE)
    nx.draw_networkx_labels(graph, at, ax=axes, font_size=8, verticalalignment="bottom", clip_on=False)
    figure.colorbar(points, ax=axes, shrink=0.2, label="p.adjust")
    axes.margins(0.15)
    axes.axis("off")
    figure.savefig("process_map.png", dpi=100, bbox_inches="tight")
    plt.close(figure)

    # Draw the genes behind the top five.
    symbols = dict(zip(changed["ensembl"], changed["gene"]))
    folds = dict(zip(changed["gene"], np.clip(changed["log2FoldChange"], -2, 2)))
    graph, genes = draw_genes(found.head(5), symbols, folds, "top_five_genes.png")
    print(f"genes in the top five: {len(genes)}, in three or more of them: {sum(graph.degree(g) >= 3 for g in genes)}")
    draw_genes(found.iloc[[0, 2, 3, 7, 8]], symbols, folds, "chosen_genes.png")

    # Save the results.
    found[KEEP].to_csv("processes.csv", index=False)
    everything[KEEP].to_csv("all_processes.csv", index=False)
    pd.concat(one_way)[["key"] + KEEP[1:]].to_csv("up_and_down.csv", index=False)
    pd.DataFrame({"pair": [" - ".join(sorted(link[:2])) for link in links], "weight": [link[2] for link in links]}).to_csv("links.csv", index=False)
    print("saved processes.csv, all_processes.csv, up_and_down.csv and links.csv")
