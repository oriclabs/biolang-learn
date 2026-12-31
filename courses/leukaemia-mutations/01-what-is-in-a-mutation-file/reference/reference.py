"""The lesson in pandas, and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


# What does the file hold?
CHANGING = ["Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site", "Translation_Start_Site"]
everything = pd.read_csv("data/tcga_laml.maf.gz", sep="\t")
maf = everything[everything["Variant_Classification"].isin(CHANGING)]
patients = everything["Tumor_Sample_Barcode"].unique()
print(len(everything), "variants of", len(patients), "patients;", len(maf), "change a protein")

# Which kinds of changes are there?
counts = pd.crosstab(maf["Tumor_Sample_Barcode"], maf["Variant_Classification"]).reindex(patients, fill_value=0)
counts["total"] = counts.sum(axis=1)
kinds = pd.DataFrame({"kind": counts.columns, "variants": counts.sum().values, "mean": counts.mean().values, "median": counts.median().values})
print(kinds)
kinds.to_csv("kinds.csv", index=False)
fig, ax = figure()
shown = kinds[kinds["kind"] != "total"].sort_values("variants")
ax.barh(shown["kind"], shown["variants"], color=COLORS[0])
ax.set(xlabel="variants")
save(fig, "kinds.svg")

# How many does each patient have?
samples = counts["total"].rename("variants").rename_axis("patient").reset_index()
samples.sort_values("patient").to_csv("samples.csv", index=False)
fig, ax = figure()
ax.bar(range(1, len(patients) + 1), samples["variants"].sort_values(ascending=False), width=0.9, color=COLORS[0])
ax.axhline(samples["variants"].median(), color="black", linestyle="--")
ax.set(xlabel="patients, from most to fewest", ylabel="variants")
save(fig, "patients.svg")

# Which genes are changed most often?
by_gene = maf.groupby("Hugo_Symbol")["Tumor_Sample_Barcode"].agg(variants="size", patients="nunique").reset_index(names="gene")
genes = by_gene.sort_values(["patients", "variants"], ascending=False, kind="stable")
top = genes.head(10).assign(percent=lambda t: 100 * t["patients"] / len(patients))
print(top)
top.to_csv("genes.csv", index=False)

# Which bases are exchanged?
OTHER = str.maketrans("ACGT", "TGCA")
single = everything[everything["Variant_Type"] == "SNP"]
change = single["Reference_Allele"] + ">" + single["Tumor_Seq_Allele2"]
change = change.where(single["Reference_Allele"].isin(["C", "T"]), change.str.translate(OTHER))
table = pd.crosstab(single["Tumor_Sample_Barcode"], change)
shares = 100 * table.div(table.sum(axis=1), axis=0)
changes = pd.DataFrame({"change": table.columns, "variants": table.sum().values, "percent": shares.mean().values})
print(changes)
changes.to_csv("changes.csv", index=False)
fig, ax = figure()
ax.boxplot(shares.values, tick_labels=shares.columns)
ax.set(ylabel="percent of a patient's changes")
save(fig, "changes.svg")

# Which cells carry the change?
shown = maf[maf["Hugo_Symbol"].isin(top["gene"])].dropna(subset="i_TumorVAF_WU")
middle = shown.groupby("Hugo_Symbol")["i_TumorVAF_WU"].agg(variants="size", median="median").reset_index(names="gene")
print(middle)
middle.to_csv("vaf.csv", index=False)
fig, ax = figure()
ax.boxplot([shown.loc[shown["Hugo_Symbol"] == g, "i_TumorVAF_WU"] for g in top["gene"]], tick_labels=top["gene"])
ax.axhline(50, color="black", linestyle="--")
ax.tick_params(axis="x", rotation=45)
ax.set(ylabel="percent of reads with the variant")
save(fig, "vaf.svg")

# Are these the numbers of the maftools guide?
# The course's own code gave the printed numbers; the BioLang program compares with them.
