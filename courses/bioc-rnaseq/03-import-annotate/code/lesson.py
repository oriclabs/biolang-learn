"""Importing and annotating the data: read counts of mouse cerebellum, the samples and the
genes read from three files, checked against each other and kept together, as the course
builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.

Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
4 and 8 days after influenza infection.
"""
import statistics

import biolang as bl
import pandas as pd


def quantile(values, p):
    """R's default quantile (type 7)."""
    v = sorted(values)
    h = (len(v) - 1) * p
    lo = int(h)
    return v[lo] + (h - lo) * (v[min(lo + 1, len(v) - 1)] - v[lo])


# Read the counts.
# BioLang reads the files; pandas holds them.
counts = bl.read_csv("data/GSE96870_counts_cerebellum.csv").to_pandas()
count_samples = [c for c in counts.columns if c != "gene"]
print(f"counts {len(counts)} genes x {len(count_samples)} samples")

# Read the sample information.
coldata = bl.read_csv("data/GSE96870_coldata_cerebellum.csv").to_pandas()
print(f"coldata {len(coldata)} samples x {len(coldata.columns) - 1} columns")

# Read the gene information.
rowranges = bl.read_tsv("data/GSE96870_rowranges.tsv").to_pandas()
print(f"rowranges {len(rowranges)} genes x {len(rowranges.columns) - 1} columns")
kinds = rowranges.groupby("gbkey").size().reset_index(name="genes")
print(f"kinds of gene: {', '.join(f'{k} {n}' for k, n in zip(kinds['gbkey'], kinds['genes']))}")

# Check that the names match.
print(f"samples in the same order: {str(count_samples == list(coldata['sample'])).lower()}")
print(f"genes in the same order: {str(list(counts['gene']) == list(rowranges['gene'])).lower()}")
coldata = coldata.set_index("sample", drop=False).loc[count_samples].reset_index(drop=True)
print(f"samples in the same order now: {str(count_samples == list(coldata['sample'])).lower()}")


# Put them together.
def make_se(assay, row_data, col_data):
    samples = [c for c in assay.columns if c != "gene"]
    if samples != list(col_data["sample"]):
        raise ValueError(f"the samples of the counts ({len(samples)}) are not the samples of colData ({len(col_data)})")
    if list(assay["gene"]) != list(row_data["gene"]):
        raise ValueError("the genes of the counts are not the genes of rowRanges, in order")
    return {"assay": assay, "row_data": row_data, "col_data": col_data}


se = make_se(counts, rowranges, coldata)
print(f"se {len(se['assay'])} genes x {len(se['col_data'])} samples")
for parts in [(counts, rowranges, coldata.head(3)), (counts, pd.concat([rowranges.iloc[1:], rowranges.iloc[:1]]), coldata)]:
    try:
        make_se(*parts)
    except ValueError as e:
        print(f"refused: {e}")

# Look inside.
print(f"first gene {se['assay']['gene'][0]}: {' '.join(str(se['assay'][s][0]) for s in count_samples[:6])}")
groups = ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"]
col_data = se["col_data"].assign(Label=lambda t: t["sex"] + "_" + t["time"] + "_" + t["mouse"].astype(str),
                                 Group=lambda t: t["sex"] + "_" + t["time"])
col_data = col_data.assign(rank=col_data["Group"].map(groups.index)).sort_values("rank", kind="stable").drop(columns="rank").reset_index(drop=True)
se = {**se, "col_data": col_data, "assay": se["assay"][["gene"] + list(col_data["sample"])]}
print(f"labels in order: {' '.join(se['col_data']['Label'])}")

# Answer the course's questions.
infected = se["col_data"][se["col_data"]["infection"] == "InfluenzaA"]
others = se["col_data"][se["col_data"]["infection"] == "NonInfected"]
print(f"InfluenzaA {len(infected)}, NonInfected {len(others)}")
first500 = se["assay"].head(500)


def summary_of(v):
    return (f"min {min(v):.2f} q1 {quantile(v, 0.25):.2f} median {statistics.median(v):.2f} "
            f"mean {statistics.mean(v):.2f} q3 {quantile(v, 0.75):.2f} max {max(v):.2f}")


means_infected = list(first500[list(infected["sample"])].mean(axis=1))
means_noninfected = list(first500[list(others["sample"])].mean(axis=1))
print(f"infected: {summary_of(means_infected)}")
print(f"not infected: {summary_of(means_noninfected)}")
cd = se["col_data"]
print(f"female, infected, day 8: {((cd['sex'] == 'Female') & (cd['infection'] == 'InfluenzaA') & (cd['time'] == 'Day8')).sum()}")

# Keep the mRNA genes.
print(f"mRNA genes {(se['row_data']['gbkey'] == 'mRNA').sum()} x {len(se['col_data'])} samples")

# Look up genes.
symbol = rowranges[rowranges["ENTREZID"].astype(str) == "497097"]["gene"]
print(f"Entrez 497097 is {' '.join(symbol)}")
keys = ["10", "100", "1000", "10000", "100008586", "10001"]
for g in bl.ncbi_summary(keys, "gene"):
    names = sorted(a for a in g["otheraliases"].split(", ") if a) + [g["name"]]
    print(f"  {g['uid']}: first {names[0]}, last {names[-1]}, all {' '.join(names)}")

# Save the results.
se["col_data"][["sample", "Label", "Group", "sex", "time", "infection", "mouse"]].to_csv("samples.csv", index=False)
kinds.to_csv("gene_types.csv", index=False)
print("saved samples.csv gene_types.csv")
