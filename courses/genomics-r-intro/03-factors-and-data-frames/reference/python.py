"""The course's episode "R Basics continued - factors and data frames", step by step in
pandas and matplotlib (no BioLang). Writes the tables and figures the other programs write.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import pandas as pd

# Read the table of variant calls.
variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(variants.shape)
print(variants[["POS", "QUAL", "DP"]].describe())

# Keep four columns.
subset = variants.iloc[:, [0, 1, 2, 5]]
print(subset.dtypes)
alt_alleles = subset["ALT"]
print(alt_alleles.head(6).tolist())

# Count the bases the SNPs change to.
# pandas' Categorical is R's factor: its categories are the levels.
snps = pd.Series([a for b in "ATGC" for a in alt_alleles if a == b])
factor_snps = pd.Categorical(snps)
counts = pd.Series(factor_snps).value_counts().reindex(factor_snps.categories)
print(counts)

def bars(order, file):
    heights = [counts[b] for b in order]
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.bar(order, heights, color="#bebebe", edgecolor="black", width=0.83)
    fig.savefig(file)
    plt.close(fig)

bars(list(factor_snps.categories), "snps.svg")
ordered = counts.sort_values(kind="stable").index.tolist()
bars(ordered, "snps_ordered.svg")
print(ordered)

# Pick values by row and column.
print(variants.iloc[0, 0], variants.iloc[1, 3], variants.iloc[800, 28])
print(variants.iloc[0:4, 0].tolist())
print(variants.loc[0:9, ["REF", "ALT"]])
print(variants[variants["REF"] == "A"].head())
SRR2584863_variants = variants[variants["sample_id"] == "SRR2584863"]
print(SRR2584863_variants.shape)

# Change a value's type.
print(pd.to_numeric(pd.Series(["3", "11", "X", "6"]), errors="coerce").tolist())
print(pd.to_numeric(pd.Series(["8762685", "66560624", "67545785", "154039662"])).tolist())
print((factor_snps.codes[:6] + 1).tolist())

# Sort the rows.
print(variants["DP"].max())
print(variants.sort_values("DP", kind="stable")["DP"].head(6).tolist())
print(variants.sort_values("DP", ascending=False, kind="stable")["DP"].head(6).tolist())

# Rename a column and save.
print(variants.rename(columns={"sample_id": "strain"}).columns[:3].tolist())
SRR2584863_variants[["POS", "sample_id", "REF", "ALT", "DP"]].to_csv("SRR2584863_variants.csv", index=False)

# Read the samples' spreadsheet.
Ecoli_metadata = pd.read_excel("data/Ecoli_metadata.xlsx")
print(Ecoli_metadata.head())
print(Ecoli_metadata.shape)
print(Ecoli_metadata["cit"].value_counts().sort_index())
print(Ecoli_metadata.iloc[6, 6])
print(Ecoli_metadata["genome_size"].median())
Ecoli_metadata = Ecoli_metadata.rename(columns={"sample": "sample_id"})
Ecoli_metadata["genome_size_bp"] = Ecoli_metadata["genome_size"] * 1000000
Ecoli_metadata[["sample_id", "generation", "cit", "genome_size_bp"]].to_csv("exercise_solution.csv", index=False)
