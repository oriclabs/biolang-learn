"""Next steps: the counts of the RNA-seq table kept together with what is known about the
samples and the genes, as Bioconductor's SummarizedExperiment keeps them, subset as one,
then worked on as one long table, as tidySummarizedExperiment does.

Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
influenza infection (Blackmore and others, 2017).
"""
import biolang as bl
import pandas as pd

# Read the three tables.
# BioLang reads the CSV files; pandas holds them.
counts = bl.read_csv("data/count_matrix.csv").to_pandas().rename(columns={"": "gene"})
samples = [c for c in counts.columns if c != "gene"]
count_matrix = counts[samples].to_numpy()
print(f"count_matrix {count_matrix.shape[0]} genes x {count_matrix.shape[1]} samples")
first_rows = [f"{counts['gene'][i]} {' '.join(str(int(v)) for v in count_matrix[i][:3])}" for i in range(5)]
print(f"first five genes, first three samples: {'; '.join(first_rows)}")
sample_metadata = bl.read_csv("data/sample_metadata.csv").to_pandas()
print(f"sample_metadata {len(sample_metadata)} rows, {len(sample_metadata.columns)} columns: {' '.join(sample_metadata.columns)}")
gene_metadata = bl.read_csv("data/gene_metadata.csv").to_pandas()
print(f"gene_metadata {len(gene_metadata)} rows, {len(gene_metadata.columns)} columns")

# Put them together.
same_genes = list(counts["gene"]) == list(gene_metadata["gene"])
same_samples = samples == list(sample_metadata["sample"])
print(f"genes in the same order {str(same_genes).lower()}; samples in the same order {str(same_samples).lower()}")
se = {"assay": counts, "col_data": sample_metadata, "row_data": gene_metadata}


def describe(e):
    return f"{len(e['assay'])} genes x {len(e['col_data'])} samples"


print(f"se {describe(se)}; assay columns {len(se['assay'].columns) - 1}, colData {len(se['col_data'].columns)} columns, rowData {len(se['row_data'].columns)} columns")


# Take a subset.
def subset(e, keep_gene, keep_sample):
    rows = [i for i in range(len(e["assay"])) if keep_gene(i, e["row_data"])]
    cols = [j for j in range(len(e["col_data"])) if keep_sample(j, e["col_data"])]
    names = [e["col_data"]["sample"][j] for j in cols]
    return {
        "assay": e["assay"].iloc[rows][["gene"] + names].reset_index(drop=True),
        "col_data": e["col_data"].iloc[cols].reset_index(drop=True),
        "row_data": e["row_data"].iloc[rows].reset_index(drop=True),
    }


se1 = subset(se, lambda i, g: i < 5, lambda j, s: j < 3)
print(f"se[1:5, 1:3] {describe(se1)}: genes {' '.join(se1['row_data']['gene'])}; samples {' '.join(se1['col_data']['sample'])}")
mirna = subset(se, lambda i, g: g["gene_biotype"][i] == "miRNA", lambda j, s: s["infection"][j] == "NonInfected")
print(f"miRNA genes in samples not infected: {describe(mirna)}; genes {' '.join(mirna['row_data']['gene'])}")
mirna["assay"].to_csv("mirna_noninfected.csv", index=False)
not_day4 = subset(se, lambda i, g: i < 3, lambda j, s: s["time"][j] != 4)
print(f"first three genes, not day 4: {describe(not_day4)}")
not_day4["assay"].to_csv("first_genes_not_day4.csv", index=False)

# The same from the long table.
rna = bl.read_csv("data/rnaseq.csv").to_pandas()
long_way = rna[rna["gene"].isin(["Asl", "Apod", "Cyd2d22"]) & (rna["time"] != 4)][["expression"]]
print(f"from rnaseq.csv: {len(long_way)} values (Cyd2d22 is a typo in the course, so only Asl and Apod)")

# Add sample information.
se = {**se, "col_data": se["col_data"].assign(center="University of Illinois")}
print(f"colData now {len(se['col_data'].columns)} columns, the last {se['col_data'].columns[9]}: {se['col_data']['center'][0]}")

# Work on it as one long table.
long = (se["assay"].melt(id_vars="gene", var_name="sample", value_name="counts", ignore_index=False)
        .sort_index(kind="stable").reset_index(drop=True)
        .merge(se["col_data"], on="sample", how="left"))
print(f"as a long table {len(long)} rows, {len(long.columns)} columns")
print(f"sample GSM2545336: {(long['sample'] == 'GSM2545336').sum()} rows; females: {(long['sex'] == 'Female').sum()} rows")
print(f"sample and sex only: {len(long[['sample', 'sex']].columns)} columns")
moved = long.assign(center="Heidelberg University")
print(f"center changed to {moved['center'][0]}")
total_counts = long.groupby("sample")["counts"].sum().reset_index(name="total_counts")
most = total_counts.sort_values("total_counts", ascending=False, kind="stable").iloc[0]
least = total_counts.sort_values("total_counts", kind="stable").iloc[0]
print(f"total counts: most {most['sample']} {most['total_counts']}, least {least['sample']} {least['total_counts']}")
total_counts.to_csv("total_counts.csv", index=False)

# Draw the counts of each sample.
plus_one = long.assign(counts1=long["counts"] + 1)
bl.save_svg(bl.layered_plot(plus_one, {"x": "counts1", "group": "sample", "color_by": "infection", "x_scale": "log10", "theme": "bw",
                                       "xlabel": "counts + 1", "width": 504, "height": 504, "layers": [{"geom": "density"}]}), "counts_density.svg")
print("saved mirna_noninfected.csv first_genes_not_day4.csv total_counts.csv counts_density.svg")
