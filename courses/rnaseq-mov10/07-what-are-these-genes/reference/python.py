"""The same lookups with pandas. Biopython has no reader for GTF files or tables of identifiers."""
import pandas as pd

if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t")
    ours = counts["ID"]
    reads = pd.DataFrame({"gene": ours, "reads": counts.drop(columns="ID").sum(axis=1)})
    print(f"counts: {len(ours)} genes")

    # Read the annotation of the same genome.
    lines = pd.read_csv("data/Homo_sapiens.GRCh37.75.gtf.gz", sep="\t", comment="#", header=None, usecols=[0, 2, 8],
                        names=["chrom", "type", "attributes"], dtype=str)
    lines = lines[lines["type"].isin(["gene", "transcript"])].reset_index(drop=True)
    for column, key in [("ensembl", "gene_id"), ("gene", "gene_name"), ("biotype", "gene_biotype"),
                        ("transcript", "transcript_id")]:
        lines[column] = lines["attributes"].str.extract(rf'\b{key} "([^"]*)"')
    genes = lines.loc[lines["type"] == "gene", ["gene", "ensembl", "chrom", "biotype"]]
    print(f"annotation: {len(genes)} genes with {genes['gene'].nunique()} names")

    # Look up our genes.
    found = genes[genes["gene"].isin(ours)]
    lost = ours[~ours.isin(found["gene"])]
    print(f"found by name: {found['gene'].nunique()} genes, not found: {len(lost)}")
    print("the first of those:", ", ".join(lost[:8]))
    lost_reads = reads[reads["gene"].isin(lost)]
    print(f"their share of all reads: {100 * lost_reads['reads'].sum() / reads['reads'].sum():.1f}%")

    # Give each gene one identifier.
    print(f"with several identifiers: {(found['gene'].value_counts() > 1).sum()} genes")
    on_genome = found[found["chrom"].isin([str(n) for n in range(1, 23)] + ["X", "Y", "MT"])]
    print(f"  still several without the alternative sequences: {(on_genome['gene'].value_counts() > 1).sum()}")
    one_each = on_genome.drop_duplicates("gene")
    print(f"one identifier each: {len(one_each)} genes")

    # See what kinds of gene they are.
    kinds = one_each["biotype"].value_counts().rename_axis("biotype").reset_index(name="count")
    for kind in kinds.head(5).itertuples():
        print(f"  {kind[1]}: {kind[2]}")

    # Add the Entrez identifiers.
    entrez = pd.read_csv("data/Homo_sapiens.GRCh38.115.entrez.tsv.gz", sep="\t", dtype=str)
    entrez = entrez.loc[entrez["db_name"] == "EntrezGene", ["gene_stable_id", "xref"]].drop_duplicates()
    entrez.columns = ["ensembl", "entrez"]
    has_two = entrez["ensembl"].value_counts().loc[lambda n: n > 1].index
    print(f"with several Entrez identifiers: {one_each['ensembl'].isin(has_two).sum()} genes")
    annotated = one_each.merge(entrez.drop_duplicates("ensembl"), on="ensembl", how="left")
    without = annotated[annotated["entrez"].isna()]
    print(f"without one: {len(without)} genes, {(without['biotype'] == 'protein_coding').sum()} of them protein-coding")
    print("Entrez identifiers that two or more of our genes share:", (annotated["entrez"].value_counts() > 1).sum())
    print(annotated[annotated["gene"].isin(["MOV10", "TXNIP", "NEAT1", "H1F0"])].sort_values("gene").to_string(index=False))

    # List the transcripts of each gene.
    transcripts = lines.loc[(lines["type"] == "transcript") & lines["ensembl"].isin(annotated["ensembl"]),
                            ["transcript", "ensembl", "gene"]]
    print(f"transcripts of these genes: {len(transcripts)}, {(transcripts['gene'] == 'MOV10').sum()} of them of MOV10")

    # Save the results.
    annotated.to_csv("annotated.csv", index=False)
    kinds.to_csv("biotypes.csv", index=False)
    transcripts.to_csv("tx2gene.csv", index=False)
    lost_reads.to_csv("not_found.csv", index=False)
    print("saved annotated.csv, biotypes.csv, tx2gene.csv and not_found.csv")
