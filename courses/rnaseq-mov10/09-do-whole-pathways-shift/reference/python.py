"""The same questions in Python: PyDESeq2 for the changes, GSEApy for the enrichment.

Biopython has no RNA-seq tools and no enrichment analysis, so there is no Biopython version.
"""
import matplotlib
matplotlib.use("agg")
import gseapy
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

KEEP = {"Term": "term", "ES": "es", "NES": "nes", "NOM p-val": "p_value", "FDR q-val": "padj"}


def enrich(ranking, file):
    """Every set of 20 to 500 ranked genes. The p-values count 1,000 shuffles, so none is below 1 in 1,000."""
    result = gseapy.prerank(rnk=ranking, gene_sets=file, min_size=20, max_size=500, permutation_num=1000,
                            weight=1, seed=123456, threads=4, outdir=None, no_plot=True)
    table = result.res2d.rename(columns=KEEP)
    table["size"] = table["Tag %"].str.split("/").str[1].astype(int)
    table["leading"] = table["Lead_genes"].str.count(";") + 1
    for column in ["es", "nes", "p_value", "padj"]:
        table[column] = table[column].astype(float)
    return result, table


if __name__ == "__main__":
    # Rank every gene.
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3}, index=counts.columns)
    samples["group"] = pd.Categorical(samples["group"], ["control", "knockdown", "overexpression"])
    inference = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group", quiet=True, inference=inference)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["group", "overexpression", "control"], alpha=0.05, quiet=True, inference=inference)
    stats.summary()
    stats.lfc_shrink(coeff="group[T.overexpression]")
    lines = pd.read_csv("data/Homo_sapiens.GRCh37.75.gtf.gz", sep="\t", comment="#", header=None, usecols=[0, 2, 8],
                        names=["chrom", "type", "attributes"], dtype=str)
    lines = lines[(lines["type"] == "gene") & lines["chrom"].isin([str(n) for n in range(1, 23)] + ["X", "Y", "MT"])]
    ids = lines["attributes"].str.extract(r'gene_id "(?P<ensembl>[^"]*)".*gene_name "(?P<gene>[^"]*)"').drop_duplicates("gene")
    entrez = pd.read_csv("data/Homo_sapiens.GRCh38.115.entrez.tsv.gz", sep="\t", dtype=str)
    entrez = entrez[entrez["db_name"] == "EntrezGene"].drop_duplicates("gene_stable_id")
    entrez = entrez[["gene_stable_id", "xref"]].set_axis(["ensembl", "entrez"], axis=1)
    genes = stats.results_df.dropna(subset=["padj"]).rename_axis("gene").reset_index().merge(ids, on="gene").merge(entrez, on="ensembl")
    genes = genes.drop_duplicates("entrez").sort_values("log2FoldChange", ascending=False, kind="stable")
    ranking = genes.set_index("entrez")["log2FoldChange"]
    symbols = dict(zip(genes["entrez"], genes["gene"]))
    print(f"ranked genes: {len(genes)}")
    print("first:", ", ".join(genes["gene"].head(5)))
    print("last:", ", ".join(genes["gene"].tail(5)))

    # Test every pathway.
    result, tested = enrich(ranking, "data/c2.cp.reactome.v2025.1.Hs.entrez.gmt")
    sure = tested[tested["padj"] < 0.05]
    print(f"pathways tested: {len(tested)}")
    print(f"shifted, about: {len(sure)}, down {(sure['nes'] < 0).sum()} and up {(sure['nes'] > 0).sum()}")
    print(tested.sort_values("nes", key=abs, ascending=False)[["term", "size", "es", "nes", "p_value"]].head(10).to_string(index=False))

    # Draw one pathway.
    for name, file in [("REACTOME_MRNA_SPLICING", "splicing.svg"), ("REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "matrix.svg")]:
        gseapy.gseaplot(rank_metric=result.ranking, term=name, ofname=file, figsize=(8, 6),
                        **{k: result.results[name][k] for k in ["hits", "nes", "pval", "fdr", "RES"]})

    # Name the leading genes.
    lead = tested.set_index("term").loc["REACTOME_MRNA_SPLICING", "Lead_genes"].split(";")
    leading = sorted((symbols[g] for g in lead), key=dict(zip(genes["gene"], genes["log2FoldChange"])).get)
    print(f"splicing, leading genes: {len(leading)}")
    print("the first of them:", ", ".join(leading[:8]))

    # Try other gene sets.
    _, signatures = enrich(ranking, "data/c6.all.v2025.1.Hs.entrez.gmt")
    print(f"cancer signatures tested: {len(signatures)}")
    print(f"shifted signatures, about: {(signatures['padj'] < 0.05).sum()}")

    # Save the results.
    columns = ["term", "size", "es", "nes", "p_value", "padj", "leading"]
    tested[columns].to_csv("pathways.csv", index=False)
    signatures[columns].to_csv("signatures.csv", index=False)
    pd.DataFrame({"gene": leading, "pathway": "REACTOME_MRNA_SPLICING"}).to_csv("splicing_genes.csv", index=False)
    print("saved pathways.csv, signatures.csv and splicing_genes.csv")
