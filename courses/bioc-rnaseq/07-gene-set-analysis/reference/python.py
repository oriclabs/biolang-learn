"""The same steps in Python: PyDESeq2 for the genes that change, SciPy's Fisher and hypergeometric
tests, Bioconductor's annotation files read with sqlite3, KEGG's REST service, and matplotlib.

Run from the lesson's folder, with data/ beside it. Prints the numbers and writes the tables the
other programs write, and draws the plots. The over-representation tests follow clusterProfiler's
rules, written out here: Python has no package that applies them as it does.
"""
import math
import os
import sqlite3
import tarfile
import textwrap
import urllib.request

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Rectangle
from matplotlib_venn import venn2
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.stats import false_discovery_control, fisher_exact, hypergeom


def unpack(archive, member, file):
    """Bioconductor's annotation package holds a SQLite file: take it out once, open it read-only."""
    if not os.path.exists(file):
        with tarfile.open(archive) as tar:
            source = tar.extractfile(member)
            with open(file, "wb") as out:
                out.write(source.read())
    return sqlite3.connect(f"file:{file}?mode=ro", uri=True)


def kegg(path):
    with urllib.request.urlopen(f"https://rest.kegg.jp/{path}") as response:
        text = response.read().decode()
    return [line.split("\t") for line in text.splitlines() if line]


def ora_sets(genes, sets, known, names):
    """clusterProfiler's test: the background is every gene the sets know (within a universe when
    one is given), each set counted within it, sets of 10 to 500 genes holding a gene of the list,
    BH, and qvalue's q-value with lambda 0.05."""
    query = sorted({g for g in genes if g in known})
    hit = set(query)
    rows = []
    for name, members in sets.items():
        inside = {g for g in members if g in known}
        k = len(inside & hit)
        if 10 <= len(inside) <= 500 and k > 0:
            p = hypergeom.sf(k - 1, len(known), len(inside), len(query))
            rows.append((name, k, len(inside), p))
    t = pd.DataFrame(rows, columns=["ID", "Count", "size", "pvalue"]).sort_values("pvalue", kind="stable")
    t["p.adjust"] = false_discovery_control(t["pvalue"], method="bh")
    pi0 = min(1.0, (t["pvalue"] >= 0.05).mean() / 0.95)
    t["qvalue"] = pi0 * t["p.adjust"]
    t["Description"] = t["ID"].map(names)
    t["GeneRatio"] = t["Count"].astype(str) + f"/{len(query)}"
    t["BgRatio"] = t["size"].astype(str) + f"/{len(known)}"
    return t[["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count"]].reset_index(drop=True)


def ora(genes, sets, universe=None):
    """The course's ora(): the universe is every gene of the sets unless one is given."""
    universe = set(g for s in sets.values() for g in s) if universe is None else set(universe)
    mine = set(genes) & universe
    rows = []
    for name, members in sets.items():
        inside = set(members) & universe
        hits = len(mine & inside)
        p = 1 - hypergeom.cdf(hits - 1, len(universe), len(mine), len(inside))
        rows.append((name, hits, len(mine), len(inside), len(universe), p))
    t = pd.DataFrame(rows, columns=["gene_set", "hits", "n_genes", "gene_set_size", "n_total", "p_value"])
    t["p_adjust"] = false_discovery_control(t["p_value"], method="bh")
    return t


def bars(ax, labels, values, colors, texts=None):
    ax.barh(range(len(labels)), values, color=colors)
    ax.set_yticks(range(len(labels)), labels)
    ax.invert_yaxis()
    if texts is not None:
        for i, (v, s) in enumerate(zip(values, texts)):
            ax.text(v, i, s, ha="right", va="center", color="white")


if __name__ == "__main__":
    # Read the data and find the genes that change.
    counts_all = pd.read_csv("data/GSE96870_counts_cerebellum.csv", index_col=0)
    samples = pd.read_csv("data/GSE96870_coldata_cerebellum.csv", index_col=0)
    rows = pd.read_csv("data/GSE96870_rowranges.tsv", sep="\t", dtype={"ENTREZID": str}, quoting=3)
    rows = rows[rows["gbkey"] == "mRNA"]
    counts = counts_all.loc[[g for g in counts_all.index if g in set(rows["gene"])], samples.index]
    work = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples[["sex", "time"]], design="~ sex + time",
                       inference=work, quiet=True)
    dds.deseq2()
    sex = DeseqStats(dds, contrast=["sex", "Male", "Female"], alpha=0.1, inference=work, quiet=True)
    sex.summary()
    res_sex = sex.results_df
    sex_de = list(res_sex.index[res_sex["padj"] < 0.05])
    print(f"genes {len(counts)}, changed between the sexes {len(sex_de)}")
    print("first:", " ".join(sex_de[:6]))

    # The genes on X and Y.
    total = list(counts.index)
    xy = list(rows.loc[rows["seqnames"].isin(["X", "Y"]), "gene"])
    print(f"genes on X and Y {len(xy)}")
    print("first:", " ".join(xy[:6]))
    fig, ax = plt.subplots(figsize=(7, 7))
    venn2([set(sex_de), set(xy)], set_labels=("sexDEgenes", "XY gene set"), ax=ax)
    ax.set_title(f"|universe| = {len(total)}")
    fig.savefig("venn.svg")
    plt.close(fig)

    # Fisher's exact test.
    n, n_01, n_10 = len(counts), len(xy), len(sex_de)
    n_11 = len(set(sex_de) & set(xy))
    n_12, n_21, n_20, n_02 = n_10 - n_11, n_01 - n_11, n - n_10, n - n_01
    n_22 = n_02 - n_12
    print(np.array([[n_11, n_12, n_10], [n_21, n_22, n_20], [n_01, n_02, n]]))
    fisher = fisher_exact([[n_11, n_12], [n_21, n_22]], alternative="greater")
    from scipy.stats.contingency import odds_ratio
    conditional = odds_ratio([[n_11, n_12], [n_21, n_22]], kind="conditional").statistic
    print(f"Fisher p {fisher.pvalue:.5e}, odds ratio {conditional:.5e}")
    other = fisher_exact([[13, 1121], [41, 20023]], alternative="greater")
    print(f"the course's other table: p {other.pvalue:.5e}")

    # The hypergeometric distribution.
    px = [0.265558584415397, 0.4051800937805, 0.227998431474826, 0.655734561894273, 0.499815452509004,
          0.790203021620919, 0.190727806294193, 0.5948854361745, 0.590348041335212, 0.701371267527627,
          0.399560149854168, 0.370056348543549, 0.551192136120043, 0.34426451986819, 0.367914356902751,
          0.746440192372436, 0.516706707602133, 0.720816344122821, 0.477930142383433, 0.221827088189319,
          0.764184272394126, 0.365277512319787, 0.590576131115629, 0.253447497104546, 0.492006503310369,
          0.207780984770145, 0.374589618485104, 0.638345122517968, 0.539185249374838, 0.324656337459692]
    py = [0.200414425795013, 0.496746241283421, 0.328395436565916, 0.216244738881687, 0.581476879899202,
          0.323180092526939, 0.177885927574307, 0.392278529795337, 0.355995835642594, 0.339471064137756,
          0.178918945431975, 0.490754607978034, 0.596389652718568, 0.197147326999494, 0.540916212091821,
          0.348683538189199, 0.276844146785695, 0.575957542448111, 0.529144088565831, 0.220449103706845,
          0.434979274758531, 0.206268221524961, 0.501870665347459, 0.390398743539801, 0.531222289671245,
          0.463941228366405, 0.341052043179242, 0.591816574451012, 0.150644257730806, 0.354612789072436]
    fig = plt.figure(figsize=(12, 9))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect(9 / 12)
    ax.axis("off")
    ax.plot([0.1, 0.1, 0.9, 0.9], [0.7, 0.1, 0.1, 0.7], color="black")
    ax.add_patch(Rectangle((0.45, 0.25), 0.66 - 0.45, 0.8 - 0.25, facecolor="#EEEEEE", edgecolor="none"))
    for i, (x, y) in enumerate(zip(px, py)):
        ax.add_patch(Circle((x, y), 0.02 * 9 / 12, facecolor="red" if i % 2 == 0 else "blue", edgecolor="black"))
    ax.plot([0.45, 0.45, 0.66, 0.66], [0.8, 0.25, 0.25, 0.8], color="black")
    ax.text(0.1, 0.9, "In total n genes", fontsize=16, va="center")
    ax.text(0.6, 0.9, "Pick n_+1 XY genes", fontsize=16, va="center")
    ax.plot([0.52, 0.59], [0.8, 0.89], color="black")
    for x, color, words in [(0.1, "red", "n_1+ DE genes"), (0.3, "blue", "n_2+ non-DE genes")]:
        ax.add_patch(Circle((x, 0.05), 0.02 * 9 / 12, facecolor=color, edgecolor="black"))
        ax.text(x + 0.03, 0.05, words, fontsize=16, va="center")
    fig.savefig("hypergeometric.svg")
    plt.close(fig)
    p_hyper = 1 - hypergeom.cdf(n_11 - 1, n, n_10, n_01)
    p_upper = hypergeom.sf(n_11 - 1, n, n_10, n_01)
    p_turned = 1 - hypergeom.cdf(n_11 - 1, n, n_01, n_10)
    print(f"hypergeometric p {p_hyper:.5e}, upper tail {p_upper:.5e}, turned {p_turned:.5e}")
    pd.DataFrame({"name": ["genes", "sex_de", "xy_genes", "both", "fisher_p", "odds_ratio", "other_table_p",
                           "phyper_p", "phyper_upper_p", "phyper_turned_p"],
                  "value": [n, n_10, n_01, n_11, fisher.pvalue, conditional, other.pvalue, p_hyper, p_upper, p_turned]}
                 ).to_csv("numbers.csv", index=False)

    # Gene sets as a list and as a table.
    lt = {"gene_set_1": ["gene_1", "gene_2", "gene_3"],
          "gene_set_2": ["gene_1", "gene_3", "gene_4", "gene_5", "gene_6"],
          "gene_set_3": ["gene_4", "gene_7"]}
    df = pd.DataFrame([(s, g) for s, genes in lt.items() for g in genes], columns=["gene_set", "gene"])
    print(df)
    print(df.groupby("gene_set")["gene"].apply(list).to_dict())
    df.to_csv("gene_set_table.csv", index=False)

    # Gene Ontology gene sets.
    hs = unpack("data/org.Hs.eg.db_3.22.0.tar.gz", "org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite", "data/org.Hs.eg.sqlite")
    bp_ids = hs.execute("SELECT go_id, evidence FROM go_bp GROUP BY go_id, evidence ORDER BY MIN(rowid)").fetchall()
    print(f"BP terms with a gene directly {len(bp_ids)}")
    print("first:", " ".join(g for g, _ in bp_ids[:6]))
    bp_sets = pd.read_sql("SELECT go_id, COUNT(DISTINCT gene_id) AS genes FROM go_bp_all JOIN genes USING (_id) "
                          "WHERE go_id IN (SELECT go_id FROM go_bp) GROUP BY go_id", hs)
    print(f"BP gene sets {len(bp_ids)}, {len(bp_sets)} terms")
    bp_sets.to_csv("go_bp_human.csv", index=False)

    # KEGG gene sets.
    links = pd.DataFrame([(a.replace("hsa:", ""), b.replace("path:", "")) for a, b in kegg("link/pathway/hsa")],
                         columns=["gene", "pathway"])
    print(links.head(6))
    names = pd.DataFrame(kegg("list/pathway/hsa"), columns=["pathway", "name"])
    print(names.head(6))
    human = links.groupby("pathway")["gene"].nunique().rename("genes").reset_index()
    human.merge(names, on="pathway", how="left").to_csv("kegg_human.csv", index=False)

    # MSigDB gene sets: the hallmark collection of mouse.
    hallmark = {}
    with open("data/mh.all.v2025.1.Mm.symbols.gmt") as gmt:
        for line in gmt:
            fields = line.rstrip("\n").split("\t")
            hallmark[fields[0]] = [g for g in fields[2:] if g]
    gene_sets = pd.DataFrame([(s, g) for s, genes in hallmark.items() for g in genes], columns=["gs_name", "gene_symbol"])
    print(gene_sets.head(6))
    print(f"hallmark sets {len(hallmark)}")
    pd.DataFrame({"gs_name": list(hallmark), "genes": [len(v) for v in hallmark.values()]}).to_csv("hallmark_sets.csv", index=False)

    # The genes that change between day 0 and day 8.
    time = DeseqStats(dds, contrast=["time", "Day8", "Day0"], alpha=0.1, inference=work, quiet=True)
    time.summary()
    res_time = time.results_df
    def found(keep):
        return list(res_time.index[(res_time["padj"] < 0.05) & keep(res_time["log2FoldChange"])])
    time_de = found(lambda l: l.abs() > math.log2(1.5))
    print(f"changed between day 0 and day 8 {len(time_de)}")
    print("first:", " ".join(time_de[:6]))

    # GO enrichment.
    mm = unpack("data/org.Mm.eg.db_3.22.0.tar.gz", "org.Mm.eg.db/inst/extdata/org.Mm.eg.sqlite", "data/org.Mm.eg.sqlite")
    go = unpack("data/GO.db_3.22.0.tar.gz", "GO.db/inst/extdata/GO.sqlite", "data/GO.sqlite")
    pairs = mm.execute("SELECT DISTINCT go_id, symbol FROM go_bp_all JOIN gene_info USING (_id)").fetchall()
    go_sets = {}
    for term, symbol in pairs:
        go_sets.setdefault(term, []).append(symbol)
    go_known = {s for _, s in pairs}
    go_names = dict(go.execute("SELECT go_id, term FROM go_term WHERE ontology = 'BP'").fetchall())
    go_time = ora_sets(time_de, go_sets, go_known, go_names)
    cut = go_time[(go_time["p.adjust"] < 0.05) & (go_time["pvalue"] < 0.05) & (go_time["qvalue"] < 0.2)]
    print(f"GO terms below the cut-offs {len(cut)}")
    print(f"GO terms tested {len(go_time)}, universe {len(go_known)}, genes in it {go_time['GeneRatio'][0].split('/')[1]}")
    print(go_time.head(6)[["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust"]])
    go_time.to_csv("enrich_go.csv", index=False)

    # KEGG pathway enrichment.
    first = dict(mm.execute("SELECT symbol, gene_id FROM gene_info JOIN genes USING (_id) "
                            "WHERE _id IN (SELECT MIN(_id) FROM gene_info GROUP BY symbol)").fetchall())
    time_ids = [first[g] for g in time_de if g in first]
    print(f"Entrez IDs {len(time_ids)}")
    mmu = [(a.replace("mmu:", ""), b.replace("path:", "")) for a, b in kegg("link/pathway/mmu")]
    kegg_sets = {}
    for gene, pathway in mmu:
        kegg_sets.setdefault(pathway, [])
        if gene not in kegg_sets[pathway]:
            kegg_sets[pathway].append(gene)
    kegg_names = {p: n.replace(" - Mus musculus (house mouse)", "") for p, n in kegg("list/pathway/mmu")}
    kegg_time = ora_sets(time_ids, kegg_sets, {g for g, _ in mmu}, kegg_names)
    print(kegg_time.head(6)[["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust"]])
    kegg_time.to_csv("enrich_kegg.csv", index=False)

    # MSigDB enrichment.
    hallmark_time = ora_sets(time_de, hallmark, set(gene_sets["gene_symbol"]), {s: s for s in hallmark})
    print(hallmark_time.head(6)[["ID", "GeneRatio", "BgRatio", "pvalue", "p.adjust"]])
    hallmark_time.to_csv("enrich_hallmark.csv", index=False)

    # Your own ORA.
    df1 = ora(time_de, hallmark)
    df2 = ora(time_de, hallmark, total)
    df3 = ora(time_de, hallmark, [r[0] for r in mm.execute("SELECT symbol FROM gene_info")])
    print(df2.head(6))
    print(f"universes {df1['n_total'][0]} {df2['n_total'][0]} {df3['n_total'][0]}")
    pd.DataFrame({"gene_set": df1["gene_set"], "hits": df1["hits"], "gene_set_size": df1["gene_set_size"],
                  "p_hallmark": df1["p_value"], "padj_hallmark": df1["p_adjust"], "p_coding": df2["p_value"],
                  "padj_coding": df2["p_adjust"], "p_all": df3["p_value"], "padj_all": df3["p_adjust"]}
                 ).to_csv("ora_hallmark.csv", index=False)
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(df1["p_value"], df2["p_value"], color="#DF536B", s=20, label="all protein-coding genes as universe")
    ax.scatter(df1["p_value"], df3["p_value"], color="#2297E6", s=20, label="all genes as universe")
    ax.plot([0, 1], [0, 1], "k--", linewidth=1)
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(-0.04, 1.04)
    ax.set_xlabel("all hallmark genes as universe (p-values)")
    ax.set_ylabel("p-values")
    ax.set_title("compare universes", fontweight="bold")
    ax.legend(loc="upper left")
    fig.savefig("compare_universes.svg")
    plt.close(fig)

    # Visualization.
    top20 = go_time.head(20)
    wrap = [textwrap.fill(d, 30) for d in top20["Description"]]
    padj = top20["p.adjust"]
    span = (padj - padj.min()) / (padj.max() - padj.min())
    ramp = matplotlib.colors.LinearSegmentedColormap.from_list("enrich", ["#e06663", "#327eba"])
    fig, ax = plt.subplots(figsize=(8, 8))
    bars(ax, wrap, top20["Count"], [ramp(v) for v in span])
    ax.set_xlabel("Count")
    fig.colorbar(matplotlib.cm.ScalarMappable(matplotlib.colors.Normalize(padj.min(), padj.max()), ramp), ax=ax, label="p.adjust")
    fig.tight_layout()
    fig.savefig("go_barplot.svg")
    plt.close(fig)
    ratio = top20["Count"] / top20["GeneRatio"].str.split("/").str[1].astype(float)
    order = np.argsort(ratio.to_numpy(), kind="stable")
    fig, ax = plt.subplots(figsize=(8, 8))
    dots = ax.scatter(ratio.to_numpy()[order], range(20), c=padj.to_numpy()[order], cmap=ramp,
                      s=top20["Count"].to_numpy()[order] * 6, edgecolors="black")
    ax.set_yticks(range(20), [wrap[i] for i in order])
    ax.set_xlabel("GeneRatio")
    fig.colorbar(dots, ax=ax, label="p.adjust")
    fig.tight_layout()
    fig.savefig("go_dotplot.svg")
    plt.close(fig)
    in_list = float(go_time["GeneRatio"][0].split("/")[1])
    universe_size = float(go_time["BgRatio"][0].split("/")[1])
    size = go_time["BgRatio"].str.split("/").str[0].astype(float)
    metrics = go_time.copy()
    metrics["DE_Ratio"] = metrics["Count"] / size
    metrics["GS_size"] = size
    metrics["log2_Enrichment"] = np.log((metrics["Count"] / in_list) / (size / universe_size))
    mean = size * in_list / universe_size
    variance = size * in_list / universe_size * (universe_size - in_list) * (universe_size - size) / universe_size / (universe_size - 1)
    metrics["zScore"] = (metrics["Count"] - mean) / np.sqrt(variance)
    metrics[["ID", "DE_Ratio", "GS_size", "log2_Enrichment", "zScore"]].to_csv("go_metrics.csv", index=False)
    ten = metrics.head(10)
    blues = matplotlib.colors.LinearSegmentedColormap.from_list("ggplot", ["#132B43", "#56B1F7"])
    shade = (ten["DE_Ratio"] - ten["DE_Ratio"].min()) / (ten["DE_Ratio"].max() - ten["DE_Ratio"].min())
    fig, ax = plt.subplots(figsize=(8, 6))
    bars(ax, list(ten["Description"]), ten["log2_Enrichment"], [blues(v) for v in shade],
         [f"{v:.2e}" for v in ten["p.adjust"]])
    ax.set_xlabel("log2_Enrichment")
    fig.tight_layout()
    fig.savefig("enrichment_bars.svg")
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(ten["zScore"], range(10), c=ten["DE_Ratio"], cmap=blues, s=ten["Count"] * 4)
    ax.set_yticks(range(10), list(ten["Description"]))
    ax.invert_yaxis()
    ax.set_xlabel("zScore")
    fig.tight_layout()
    fig.savefig("z_scores.svg")
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(metrics["log2_Enrichment"], -np.log10(metrics["p.adjust"]), c=metrics["DE_Ratio"], cmap=blues,
               s=metrics["GS_size"] / 5)
    ax.axhline(-math.log10(0.01), linestyle="--", color="#444444")
    ax.axvline(1.5, linestyle="--", color="#444444")
    ax.set_xlabel("log2_Enrichment")
    ax.set_ylabel("-log10(p.adjust)")
    fig.savefig("enrichment_padj.png", dpi=100)
    plt.close(fig)

    # Up and down separately.
    coding_go = go_known & set(total)
    def go_of(genes):
        t = ora_sets(genes, go_sets, coding_go, go_names)
        n_10 = float(t["GeneRatio"][0].split("/")[1])
        n_all = float(t["BgRatio"][0].split("/")[1])
        t["log2_Enrichment"] = np.log((t["Count"] / n_10) / (t["BgRatio"].str.split("/").str[0].astype(float) / n_all))
        return t
    up = found(lambda l: l > math.log2(1.5))
    down = found(lambda l: l < -math.log2(1.5))
    go_up, go_down = go_of(up), go_of(down)
    print(f"up {len(up)}, down {len(down)}; GO terms {len(go_up)} and {len(go_down)}")
    columns = ["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "Count", "log2_Enrichment"]
    go_up[columns].to_csv("go_up.csv", index=False)
    go_down[columns].to_csv("go_down.csv", index=False)
    both = pd.concat([go_up.head(5), go_down.head(5)])
    fig, ax = plt.subplots(figsize=(10, 6))
    bars(ax, list(both["Description"]), both["log2_Enrichment"], ["red"] * 5 + ["darkgreen"] * 5,
         [f"{v:.2e}" for v in both["p.adjust"]])
    ax.set_xlabel("log2_Enrichment")
    fig.tight_layout()
    fig.savefig("up_down.svg")
    plt.close(fig)
