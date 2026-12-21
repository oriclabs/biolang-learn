"""The course's episode "Data Wrangling and Analyses with Tidyverse", step by step in
pandas (no BioLang).

Data wrangling: the course's table of variant calls, cut down to the columns and rows a
question needs, given new columns, counted and summed up by sample, and reshaped.

Three E. coli samples from a long-term evolution experiment, each called against the
ancestor's genome. One row per variant of a sample.
"""
import pandas as pd

# Read the table.
variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(f"rows {len(variants)} columns {len(variants.columns)}")
print(f"columns {' '.join(variants.columns)}")

# Pick columns.
four = variants[["sample_id", "REF", "ALT", "DP"]]
print(f"four columns {' '.join(four.columns)}")
print(f"without CHROM {len(variants.drop(columns='CHROM').columns)}")
# dplyr's ends_with() and contains() ignore case: so does this test.
names = list(variants.columns)
ends_b = [n for n in names if n.upper().endswith("B")]
print(f"ending in B {' '.join(ends_b)}")
with_i = ["POS"] + [n for n in names if "i" in n.lower() and n not in ("Indiv", "FILTER")]
print(f"POS and the columns with an i {' '.join(variants[with_i].columns)}")

# Pick rows.
first = variants[variants["sample_id"] == "SRR2584863"]
print(f"SRR2584863 {len(first)}")
print(f"REF T or G {variants['REF'].isin(['T', 'G']).sum()}")
print(f"indels {variants['INDEL'].sum()}")
print(f"IDV given {variants['IDV'].notna().sum()}")
print(f"QUAL >= 100 {(variants['QUAL'] >= 100).sum()}")
print(f"SRR2584863 with QUAL >= 100 {(first['QUAL'] >= 100).sum()}")
print(f"SRR2584863 with MQ >= 50 or QUAL >= 100 {((first['MQ'] >= 50) | (first['QUAL'] >= 100)).sum()}")
window = variants[(variants["POS"] >= 1e6) & (variants["POS"] <= 2e6) & (variants["QUAL"] > 200) & ~variants["INDEL"].astype(bool)]
print(f"SNPs from 1 to 2 Mb with QUAL > 200 {len(window)}")

# Chain the steps with pipes.
# pandas chains methods with dots where dplyr uses %>%.
SRR2584863_variants = variants.loc[variants["sample_id"] == "SRR2584863", ["REF", "ALT", "DP"]]
print(f"SRR2584863 rows {len(SRR2584863_variants)} columns {' '.join(SRR2584863_variants.columns)}")
# dplyr's slice(1:6) is rows 0 to 5 here; slice(10:25) is rows 9 to 24.
dp = lambda t: " ".join(str(int(x)) for x in t["DP"])
print(f"first six DP {dp(SRR2584863_variants.iloc[0:6])}")
print(f"rows 10 to 25 DP {dp(SRR2584863_variants.iloc[9:25])}")
deep = (variants[(variants["sample_id"] == "SRR2584863") & (variants["DP"] >= 10)]
        .iloc[4:11][["sample_id", "DP", "REF", "ALT", "POS"]])
print(f"deep rows 5 to 11 positions {' '.join(str(int(p)) for p in deep['POS'])}")

# Add a column.
# QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
sure = variants.assign(POLPROB=1 - 10 ** -(variants["QUAL"] / 10))[["sample_id", "POS", "QUAL", "POLPROB"]]
least = sure.sort_values("POLPROB", kind="stable").iloc[0]
print(f"columns {' '.join(sure.columns)}; least sure QUAL {least['QUAL']:g} POLPROB {least['POLPROB']:.4f}")

# Count and sum up groups.
per_sample = variants["sample_id"].value_counts().sort_index()
print(f"per sample {', '.join(f'{k} {n}' for k, n in per_sample.items())}")
indel_counts = variants["INDEL"].value_counts().sort_index()
print(f"INDEL {', '.join(f'{str(bool(k)).lower()} {n}' for k, n in indel_counts.items())}")
depth = variants.groupby("sample_id")["DP"].agg(mean_DP="mean", median_DP="median", min_DP="min", max_DP="max").reset_index()
for s in depth.itertuples():
    print(f"{s.sample_id} mean {s.mean_DP:.2f} median {s.median_DP:.1f} min {int(s.min_DP)} max {int(s.max_DP)}")
depth.to_csv("depth.csv", index=False)

# Reshape the table between long and wide.
long = variants.groupby(["sample_id", "CHROM"], as_index=False)["DP"].mean().rename(columns={"DP": "mean_DP"})
variants_wide = long.pivot(index="CHROM", columns="sample_id", values="mean_DP").reset_index()
variants_wide = variants_wide[["CHROM", "SRR2584863", "SRR2584866", "SRR2589044"]]
print(f"wide {' '.join(variants_wide.columns)}")
variants_wide.to_csv("variants_wide.csv", index=False)
back = variants_wide.melt(id_vars="CHROM", var_name="sample_id", value_name="mean_DP")
print(f"long again {len(back)} rows: {', '.join(f'{r.sample_id} {r.mean_DP:.2f}' for r in back.itertuples())}")
print("saved depth.csv variants_wide.csv")
