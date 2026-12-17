"""The course's episode "Next steps", step by step in pandas, numpy and matplotlib (no BioLang):
the three tables kept side by side and subset together, then one long table, as
SummarizedExperiment and tidySummarizedExperiment do in R.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Read the three tables.
count_matrix = pd.read_csv("data/count_matrix.csv", index_col=0)
print(count_matrix.iloc[:5])
print(count_matrix.shape)
sample_metadata = pd.read_csv("data/sample_metadata.csv")
print(sample_metadata)
gene_metadata = pd.read_csv("data/gene_metadata.csv")
print(gene_metadata.iloc[:10, :4])
# Put them together.
assert list(count_matrix.index) == list(gene_metadata["gene"])
assert list(count_matrix.columns) == list(sample_metadata["sample"])
se = {"counts": count_matrix, "colData": sample_metadata.set_index("sample", drop=False), "rowData": gene_metadata.set_index("gene", drop=False)}
# Take a subset.
rows = se["rowData"]["gene_biotype"] == "miRNA"
cols = se["colData"]["infection"] == "NonInfected"
mirna = se["counts"].loc[rows.values, cols.values]
print(mirna)
mirna.rename_axis("gene").reset_index().to_csv("mirna_noninfected.csv", index=False)
first = se["counts"].iloc[:3].loc[:, (se["colData"]["time"] != 4).values]
print(first)
first.rename_axis("gene").reset_index().to_csv("first_genes_not_day4.csv", index=False)
# The same from the long table.
rna = pd.read_csv("data/rnaseq.csv")
print(rna[rna["gene"].isin(["Asl", "Apod", "Cyd2d22"]) & (rna["time"] != 4)][["expression"]])
# Add sample information.
se["colData"]["center"] = "University of Illinois"
print(se["colData"])
# Work on it as one long table.
long = (se["counts"].rename_axis("gene").reset_index()
        .melt(id_vars="gene", var_name="sample", value_name="counts")
        .merge(se["colData"].reset_index(drop=True), on="sample"))
print(long[long["sample"] == "GSM2545336"])
print(long[long["sex"] == "Female"])
print(long[["sample", "sex"]])
total_counts = long.groupby("sample")["counts"].sum().reset_index(name="total_counts")
print(total_counts)
total_counts.to_csv("total_counts.csv", index=False)
# Draw the counts of each sample.
fig, ax = plt.subplots(figsize=(7, 7))
colour = {"InfluenzaA": "#F8766D", "NonInfected": "#00BFC4"}
for sample, part in long.groupby("sample"):
    x = np.log10(part["counts"] + 1)
    bw = 0.9 * min(x.std(), (x.quantile(0.75) - x.quantile(0.25)) / 1.34) * len(x) ** -0.2
    grid = np.linspace(x.min(), x.max(), 512)
    density = np.exp(-0.5 * ((grid[:, None] - x.to_numpy()[None, :]) / bw) ** 2).sum(axis=1) / (len(x) * bw * np.sqrt(2 * np.pi))
    ax.plot(10 ** grid, density, color=colour[part["infection"].iloc[0]])
ax.set_xscale("log")
ax.set_xlabel("counts + 1")
ax.set_ylabel("density")
fig.savefig("counts_density.svg")
plt.close(fig)
