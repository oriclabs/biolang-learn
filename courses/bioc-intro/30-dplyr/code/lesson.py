"""Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
as the course's dplyr and tidyr episode does it.

Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
influenza infection (Blackmore and others, 2017). One row per gene and sample.
"""
import numpy as np

import biolang as bl
import pandas as pd

np.seterr(divide="ignore")  # log(0) is -inf, as in R and BioLang


def wider(t, names_from, values_from, index="gene"):
    """pivot_wider: one row per index value, one column per name, both in order of appearance."""
    w = t.pivot(index=index, columns=names_from, values=values_from)
    w = w.reindex(index=t[index].unique(), columns=t[names_from].unique())
    w.columns.name = None
    return w.reset_index()


def longer(t, cols, names_to, values_to):
    """pivot_longer: each row's columns in turn, row by row."""
    keep = [c for c in t.columns if c not in cols]
    long = t.melt(id_vars=keep, value_vars=cols, var_name=names_to, value_name=values_to, ignore_index=False)
    return long.sort_index(kind="stable").reset_index(drop=True)


# Read the table.
# BioLang reads the CSV file; pandas holds it.
rna = bl.read_csv("data/rnaseq.csv").to_pandas()
print(f"rna {len(rna)} rows, {len(rna.columns)} columns")

# Pick columns.
print(f"gene, sample, tissue, expression: {len(rna[['gene', 'sample', 'tissue', 'expression']].columns)} columns")
print(f"without tissue and organism: {len(rna.drop(columns=['tissue', 'organism']).columns)} columns")

# Pick rows.
print(f"male rows {(rna['sex'] == 'Male').sum()}")
print(f"male and not infected {((rna['sex'] == 'Male') & (rna['infection'] == 'NonInfected')).sum()}")
genes = rna[["gene", "hsapiens_homolog_associated_gene_name"]]
no_human = genes[genes["hsapiens_homolog_associated_gene_name"].isna()]
print(f"no human gene named {len(no_human)}, named {len(genes) - len(no_human)}")

# Join steps with pipes.
# pandas chains methods with dots, as R's |> chains functions.
rna3 = rna[rna["sex"] == "Male"][["gene", "sample", "tissue", "expression"]]
print(f"rna3 {len(rna3)} rows, {len(rna3.columns)} columns")
high = rna.query("expression > 50000 and sex == 'Female' and time == 0")[["gene", "sample", "time", "expression", "age"]]
print(f"above 50000 in females on day 0: {len(high)} rows; genes {' '.join(high['gene'].unique())}")

# Make new columns.
hours = rna.assign(time_hours=rna["time"] * 24).assign(time_mn=lambda t: t["time_hours"] * 60)[["time", "time_hours", "time_mn"]]
print(f"first row: day {hours['time'].iloc[0]}, {hours['time_hours'].iloc[0]} hours, {hours['time_mn'].iloc[0]} minutes")
sex_genes = (rna.assign(expression=rna["expression"].pipe(np.log))
             [["gene", "chromosome_name", "phenotype_description", "sample", "expression"]]
             .query("chromosome_name == 'X' or chromosome_name == 'Y'")
             .dropna(subset=["phenotype_description"])
             .query("expression > 5"))
print(f"X or Y, described, log expression above 5: {len(sex_genes)} rows")

# Summarise groups.
by_gene = rna.groupby("gene")["expression"].mean().reset_index(name="mean_expression")
print(f"by gene {len(by_gene)} rows; first {by_gene['gene'][0]} {by_gene['mean_expression'][0]:.2f}")
by_sample = rna.groupby("sample")["expression"].mean().reset_index(name="mean_expression")
print(f"by sample {len(by_sample)} rows; first {by_sample['sample'][0]} {by_sample['mean_expression'][0]:.2f}")
by_three = rna.groupby(["gene", "infection", "time"])["expression"].agg(["mean", "median"]).reset_index()
first = by_three.iloc[0]
print(f"by gene, infection and day {len(by_three)} rows; first {first['gene']} {first['infection']} {first['time']} mean {first['mean']:.2f} median {first['median']:.1f}")
dok3 = rna[rna["gene"] == "Dok3"].groupby("time")["expression"].mean().reset_index(name="mean")
print(f"Dok3 by day {', '.join(f'{t}: {m:.1f}' for t, m in zip(dok3['time'], dok3['mean']))}")
dok3.to_csv("dok3.csv", index=False)

# Count.
infection = rna["infection"].value_counts().sort_index()
print(f"by infection {', '.join(f'{k} {v}' for k, v in infection.items())}")
counts = (rna.groupby(["infection", "time"]).size().reset_index(name="n")
          .sort_values("n", ascending=False, kind="stable")[["time", "infection", "n"]])
print(f"by infection and day {', '.join(f'{r.infection} {r.time} {r.n}' for r in counts.itertuples())}")
counts.to_csv("infection_counts.csv", index=False)
print(f"rows per sample {' '.join(map(str, rna['sample'].value_counts().unique()))}")
seq_depth = (rna.groupby("sample")["expression"].sum().reset_index(name="seq_depth")
             .sort_values("seq_depth", ascending=False, kind="stable").reset_index(drop=True))
print(f"deepest {seq_depth['sample'][0]} {seq_depth['seq_depth'][0]}, shallowest {seq_depth['sample'][21]} {seq_depth['seq_depth'][21]}")
seq_depth.to_csv("seq_depth.csv", index=False)
biotypes = (rna[rna["sample"] == "GSM2545336"].groupby("gene_biotype").size().reset_index(name="n")
            .sort_values("n", ascending=False, kind="stable").reset_index(drop=True))
print(f"biotypes in GSM2545336 {len(biotypes)}; most {biotypes['gene_biotype'][0]} {biotypes['n'][0]}")
biotypes.to_csv("biotypes.csv", index=False)
methylation = (rna[rna["phenotype_description"] == "abnormal DNA methylation"]
               .assign(log_expression=lambda t: t["expression"].pipe(np.log))
               .groupby(["gene", "time"])["log_expression"].mean().reset_index())
m0 = methylation.iloc[0]
print(f"abnormal DNA methylation genes by day {len(methylation)} rows; first {m0['gene']} {m0['time']} {m0['log_expression']:.3f}")

# Pivot wider.
rna_exp = rna[["gene", "sample", "expression"]]
rna_wide = wider(rna_exp, "sample", "expression")
print(f"rna_wide {len(rna_wide)} rows, {len(rna_wide.columns)} columns")
three_genes = ["Asl", "Apod", "Cyp2d22"]
three_samples = ["GSM2545336", "GSM2545337", "GSM2545338"]
rna_with_missing_values = rna_exp[rna_exp["gene"].isin(three_genes) & rna_exp["sample"].isin(three_samples)]
rna_with_missing_values = rna_with_missing_values.sort_values("sample", kind="stable")
rna_with_missing_values = rna_with_missing_values[~((rna_with_missing_values["gene"] == "Cyp2d22") & (rna_with_missing_values["sample"] != "GSM2545338"))]
print(f"with missing values {len(rna_with_missing_values)} rows")
wide_with_nil = wider(rna_with_missing_values, "sample", "expression")
print(f"wide {len(wide_with_nil)} rows, {int(wide_with_nil[three_samples].isna().sum().sum())} missing")
# values_fill = 0 in R: missing cells become 0.
filled = wide_with_nil.fillna({s: 0 for s in three_samples})
filled[three_samples] = filled[three_samples].astype(int)
print(f"Cyp2d22 filled {' '.join(str(filled[s][2]) for s in three_samples)}")
filled.to_csv("wide_filled.csv", index=False)

# Pivot longer.
samples = [c for c in rna_wide.columns if c != "gene"]
rna_long = longer(rna_wide, samples, "sample", "expression")
print(f"rna_long {len(rna_long)} rows, {len(rna_long.columns)} columns")
back = longer(wide_with_nil, three_samples, "sample", "expression")
print(f"missing values back to long {len(back)} rows, {int(back['expression'].isna().sum())} missing")
rna1 = wider(rna[["gene", "mouse", "expression"]], "mouse", "expression")
mice = [c for c in rna1.columns if c != "gene"]
print(f"rna1 {len(rna1)} rows, {len(rna1.columns)} columns; long again {len(longer(rna1, mice, 'mouse_id', 'counts'))} rows")
sex_means = (rna[rna["chromosome_name"].isin(["Y", "X"])]
             .groupby(["sex", "chromosome_name"])["expression"].mean().reset_index(name="mean"))
sex_chromosomes = wider(sex_means, "sex", "mean", index="chromosome_name")[["chromosome_name", "Female", "Male"]]
f, m = sex_chromosomes["Female"], sex_chromosomes["Male"]
print(f"mean on X: female {f[0]:.2f} male {m[0]:.2f}; on Y: female {f[1]:.2f} male {m[1]:.2f}")
sex_chromosomes.to_csv("sex_chromosomes.csv", index=False)
print(f"long again {len(longer(sex_chromosomes, ['Female', 'Male'], 'gender', 'mean'))} rows")

# Compare the times.
time_means = rna.groupby(["gene", "time"])["expression"].mean().reset_index(name="mean_exp")
time_means["time"] = "time" + time_means["time"].astype(str)
rna_time = wider(time_means, "time", "mean_exp")
print(f"rna_time {len(rna_time)} rows, columns {' '.join(rna_time.columns)}")
fold = rna_time.assign(time_8_vs_0=rna_time["time8"] / rna_time["time0"], time_8_vs_4=rna_time["time8"] / rna_time["time4"])
print(f"{fold['gene'][0]}: day 8 / day 0 {fold['time_8_vs_0'][0]:.3f}, day 8 / day 4 {fold['time_8_vs_4'][0]:.3f}")
fold_long = longer(fold, ["time_8_vs_0", "time_8_vs_4"], "comparisons", "Fold_changes")
print(f"fold changes long {len(fold_long)} rows")
fold.to_csv("rna_time.csv", index=False)

# Join tables.
rna_mini = rna_exp.head(10)
annot1 = bl.read_csv("data/annot1.csv").to_pandas()
joined = rna_mini.merge(annot1, on="gene", how="outer", sort=False)
print(f"rna_mini joined to annot1 {len(joined)} rows, {len(joined.columns)} columns")
joined.to_csv("joined.csv", index=False)
# annot2 names its gene column external_gene_name: rename it to join on gene.
annot2 = bl.read_csv("data/annot2.csv").to_pandas().rename(columns={"external_gene_name": "gene"})
print(f"joined to annot2 {len(rna_mini.merge(annot2, on='gene', how='outer'))} rows")
annot3 = bl.read_csv("data/annot3.csv").to_pandas()
joined3 = rna_mini.merge(annot3, on="gene", how="outer", indicator=True)
only3 = [g for g in annot3["gene"] if g not in set(rna_mini["gene"])]
print(f"joined to annot3 {len(joined3)} rows; only in annot3: {' '.join(only3)}")

# Save the table.
rna_wide.to_csv("rna_wide.csv", index=False)
print("saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv")
