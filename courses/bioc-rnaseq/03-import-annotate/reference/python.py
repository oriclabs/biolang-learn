"""The course's episode "Importing and annotating quantified data", step by step in pandas (no
BioLang): the three tables read, checked and kept together, subset, and genes looked up, the
human aliases from NCBI's E-utilities.
"""
import json
import urllib.request

import pandas as pd

# Read the counts.
counts = pd.read_csv("data/GSE96870_counts_cerebellum.csv", index_col=0)
print(counts.shape)
# Read the sample information.
coldata = pd.read_csv("data/GSE96870_coldata_cerebellum.csv", index_col=0)
print(coldata.shape)
# Read the gene information.
rowranges = pd.read_csv("data/GSE96870_rowranges.tsv", sep="\t", dtype={"ENTREZID": str}, index_col=4)
print(rowranges.shape)
kinds = rowranges["gbkey"].value_counts().sort_index()
print(kinds)
# Check that the names match.
print(list(counts.columns) == list(coldata.index), list(counts.index) == list(rowranges.index))
coldata = coldata.loc[counts.columns]
# Put them together.
assert list(rowranges.index) == list(counts.index) and list(coldata.index) == list(counts.columns)
se = {"counts": counts, "rowData": rowranges, "colData": coldata}
# Look inside.
print(se["counts"].head())
cd = se["colData"].copy()
cd["Label"] = cd["sex"] + "_" + cd["time"] + "_" + cd["mouse"].astype(str)
cd["Group"] = pd.Categorical(cd["sex"] + "_" + cd["time"], ["Female_Day0", "Male_Day0", "Female_Day4", "Male_Day4", "Female_Day8", "Male_Day8"])
cd = cd.sort_values("Group", kind="stable")
se = {**se, "colData": cd, "counts": se["counts"][cd.index]}
print(cd)
# Answer the course's questions.
print(cd["infection"].value_counts())
first500 = se["counts"].iloc[:500]
print(first500.loc[:, (cd["infection"] == "InfluenzaA").values].mean(axis=1).describe())
print(first500.loc[:, (cd["infection"] == "NonInfected").values].mean(axis=1).describe())
print(((cd["sex"] == "Female") & (cd["infection"] == "InfluenzaA") & (cd["time"] == "Day8")).sum())
# Keep the mRNA genes.
print(se["counts"][(se["rowData"]["gbkey"] == "mRNA").values].shape)
# Look up genes.
print(rowranges.index[rowranges["ENTREZID"] == "497097"].tolist())
keys = ["10", "100", "1000", "10000", "100008586", "10001"]
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&retmode=json&id=" + ",".join(keys)
with urllib.request.urlopen(url, timeout=60) as response:
    result = json.load(response)["result"]
for k in keys:
    g = result[k]
    names = sorted(a for a in g["otheraliases"].split(", ") if a) + [g["name"]]
    print(k, names[0], names[-1], names)
# Save the results.
pd.DataFrame({"sample": cd.index, "Label": cd["Label"].values, "Group": cd["Group"].astype(str).values, "sex": cd["sex"].values,
              "time": cd["time"].values, "infection": cd["infection"].values, "mouse": cd["mouse"].values}).to_csv("samples.csv", index=False)
kinds.rename_axis("gbkey").reset_index(name="genes").to_csv("gene_types.csv", index=False)
