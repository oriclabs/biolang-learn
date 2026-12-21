"""The course's episode "Manipulating and analysing data with dplyr", step by step in pandas
(no BioLang). Writes the tables the other programs write.
"""
import numpy as np
import pandas as pd

np.seterr(divide="ignore")


def wider(t, names_from, values_from, index="gene"):
    w = t.pivot(index=index, columns=names_from, values=values_from)
    w = w.reindex(index=t[index].unique(), columns=t[names_from].unique())
    w.columns.name = None
    return w.reset_index()


# Read the table.
rna = pd.read_csv("data/rnaseq.csv")
print(rna)
# Pick columns.
print(rna[["gene", "sample", "tissue", "expression"]])
print(rna.drop(columns=["tissue", "organism"]))
# Pick rows.
print(rna[rna["sex"] == "Male"])
print(rna[(rna["sex"] == "Male") & (rna["infection"] == "NonInfected")])
genes = rna[["gene", "hsapiens_homolog_associated_gene_name"]]
print(genes[genes["hsapiens_homolog_associated_gene_name"].isna()])
# Join steps with pipes.
print(rna.query("sex == 'Male'")[["gene", "sample", "tissue", "expression"]])
print(rna.query("expression > 50000 and sex == 'Female' and time == 0")[["gene", "sample", "time", "expression", "age"]])
# Make new columns.
print(rna.assign(time_hours=rna["time"] * 24).assign(time_mn=lambda t: t["time_hours"] * 60)[["time", "time_hours", "time_mn"]])
print(rna.assign(expression=np.log(rna["expression"]))
      .query("chromosome_name in ['X', 'Y'] and phenotype_description.notna() and expression > 5", engine="python"))
# Summarise groups.
print(rna.groupby("gene")["expression"].mean())
print(rna.groupby("sample")["expression"].mean())
print(rna.groupby(["gene", "infection", "time"])["expression"].agg(["mean", "median"]))
dok3 = rna[rna["gene"] == "Dok3"].groupby("time")["expression"].mean().reset_index(name="mean")
print(dok3)
dok3.to_csv("dok3.csv", index=False)
# Count.
print(rna["infection"].value_counts())
counts = (rna.groupby(["infection", "time"]).size().reset_index(name="n")
          .sort_values("n", ascending=False, kind="stable")[["time", "infection", "n"]])
print(counts)
counts.to_csv("infection_counts.csv", index=False)
print(rna["sample"].value_counts())
seq_depth = rna.groupby("sample")["expression"].sum().reset_index(name="seq_depth").sort_values("seq_depth", ascending=False)
print(seq_depth)
seq_depth.to_csv("seq_depth.csv", index=False)
biotypes = (rna[rna["sample"] == "GSM2545336"].groupby("gene_biotype").size().reset_index(name="n")
            .sort_values("n", ascending=False, kind="stable"))
print(biotypes)
biotypes.to_csv("biotypes.csv", index=False)
print(rna[rna["phenotype_description"] == "abnormal DNA methylation"]
      .assign(log_expression=lambda t: np.log(t["expression"]))
      .groupby(["gene", "time"])["log_expression"].mean())
# Pivot wider.
rna_exp = rna[["gene", "sample", "expression"]]
rna_wide = wider(rna_exp, "sample", "expression")
print(rna_wide)
three = rna_exp[rna_exp["gene"].isin(["Asl", "Apod", "Cyp2d22"]) & rna_exp["sample"].isin(["GSM2545336", "GSM2545337", "GSM2545338"])]
three = three.sort_values("sample", kind="stable")
three = three[~((three["gene"] == "Cyp2d22") & (three["sample"] != "GSM2545338"))]
wide_with_na = wider(three, "sample", "expression")
print(wide_with_na)
filled = wide_with_na.fillna(0)
filled[filled.columns[1:]] = filled[filled.columns[1:]].astype(int)
print(filled)
filled.to_csv("wide_filled.csv", index=False)
# Pivot longer.
print(rna_wide.melt(id_vars="gene", var_name="sample", value_name="expression"))
print(wide_with_na.melt(id_vars="gene", var_name="sample", value_name="expression"))
rna1 = wider(rna[["gene", "mouse", "expression"]], "mouse", "expression")
print(rna1.melt(id_vars="gene", var_name="mouse_id", value_name="counts"))
sex_means = rna[rna["chromosome_name"].isin(["Y", "X"])].groupby(["sex", "chromosome_name"])["expression"].mean().reset_index(name="mean")
sex_chromosomes = wider(sex_means, "sex", "mean", index="chromosome_name")[["chromosome_name", "Female", "Male"]]
print(sex_chromosomes)
sex_chromosomes.to_csv("sex_chromosomes.csv", index=False)
print(sex_chromosomes.melt(id_vars="chromosome_name", var_name="gender", value_name="mean"))
# Compare the times.
time_means = rna.groupby(["gene", "time"])["expression"].mean().reset_index(name="mean_exp")
time_means["time"] = "time" + time_means["time"].astype(str)
rna_time = wider(time_means, "time", "mean_exp")
fold = rna_time.assign(time_8_vs_0=rna_time["time8"] / rna_time["time0"], time_8_vs_4=rna_time["time8"] / rna_time["time4"])
print(fold)
print(fold.melt(id_vars=["gene", "time0", "time4", "time8"], var_name="comparisons", value_name="Fold_changes"))
fold.to_csv("rna_time.csv", index=False)
# Join tables.
rna_mini = rna_exp.head(10)
joined = rna_mini.merge(pd.read_csv("data/annot1.csv"), on="gene", how="outer")
print(joined)
joined.to_csv("joined.csv", index=False)
print(rna_mini.merge(pd.read_csv("data/annot2.csv"), left_on="gene", right_on="external_gene_name", how="outer"))
print(rna_mini.merge(pd.read_csv("data/annot3.csv"), on="gene", how="outer"))
# Save the table.
rna_wide.to_csv("rna_wide.csv", index=False)
