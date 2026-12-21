"""The course's episode "Starting with data", step by step in pandas, numpy and matplotlib
(no BioLang). Writes the tables and figures the other programs write.
"""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Read the table.
rna = pd.read_csv("data/rnaseq.csv")
print(rna.head())
# Look at its columns.
print(rna.dtypes)
print(rna["gene"].nunique(), rna["sample"].nunique())
# Pick rows and columns.
print(rna.iloc[0, 0], rna.iloc[0, 5], rna.iloc[0:3, 6].tolist())
n_rows = len(rna)
print(rna.iloc[[199, n_rows - 1, n_rows // 2 - 1], 0:3])
rna.head(6)[["gene", "sample", "expression", "sex", "infection", "time"]].to_csv("rna_head.csv", index=False)
# Make factors.
sex = pd.Categorical(["male", "female", "female", "male", "female"], categories=["male", "female"])
counts = pd.Series(sex).value_counts().reindex(sex.categories)
print(counts)

def bars(labels, file):
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.bar(labels, counts.values, color="#bebebe", edgecolor="black", width=0.83)
    fig.savefig(file)
    plt.close(fig)

bars(["male", "female"], "sex.svg")
bars(["M", "F"], "sex_mf.svg")
# Mix types in a table.
country_climate = pd.DataFrame({
    "country": ["Canada", "Panama", "South Africa", "Australia"],
    "climate": ["cold", "hot", "temperate", "hot/temperate"],
    "temperature": [10, 30, 18, "15"],
    "northern_hemisphere": [True, True, False, "FALSE"],
    "has_kangaroo": [False, False, False, 1],
})
print(country_climate.dtypes)
# Make a matrix.
m = np.arange(1, 10).reshape(3, 3, order="F")
print(m)
rng = np.random.default_rng(123)
print(rng.normal(size=(1000, 3)).shape)
# Work with dates.
x = pd.DataFrame({
    "year": [1996, 1992, 1987, 1986, 2000, 1990, 2002, 1994, 1997, 1985],
    "month": [2, 3, 3, 10, 1, 8, 3, 4, 5, 5],
    "day": [24, 8, 1, 5, 8, 17, 13, 10, 11, 24],
    "value": [4, 5, 1, 9, 3, 8, 10, 2, 6, 7],
})
x["date"] = pd.to_datetime(x[["year", "month", "day"]])
print(x["date"].describe())
print(x["date"].median().date())
x["date"] = x["date"].dt.strftime("%Y-%m-%d")
x.to_csv("dates.csv", index=False)
# Keep different things in a list.
l = [list(range(1, 11)), list("abcdefghijklmnopqrstuvwxyz"), x, [1, 2, 3]]
print(len(l), l[0])
# Save the table.
rna.head(6)[["gene", "sample", "expression"]].to_csv("my_rna.csv", index=False)
