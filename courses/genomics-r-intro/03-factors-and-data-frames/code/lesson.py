"""Factors and data frames: the course's table of variant calls, read, summed up, cut into
pieces and sorted, and the spreadsheet that describes the samples.

Three E. coli samples from a long-term evolution experiment, each called against the
ancestor's genome. One row per variant of a sample.
"""
import biolang as bl
import pandas as pd

# Read the table of variant calls.
variants = pd.read_csv("data/combined_tidy_vcf.csv")
print(f"dim {variants.shape[0]} {variants.shape[1]}")
# R's summary() gives each column's smallest, middle, mean and largest value.
for col in ["POS", "QUAL", "DP"]:
    s = variants[col]
    print(f"{col} min {s.min():.3f} median {s.median():.3f} mean {s.mean():.3f} max {s.max():.3f}")

# Keep four columns.
# R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column.
subset = variants.iloc[:, [0, 1, 2, 5]]
print(f"subset {' '.join(subset.columns)}")
alt_alleles = subset["ALT"]
print(f"first ALT {' '.join(alt_alleles.head(6))}")

# Count the bases the SNPs change to.
# R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order.
snps = [a for b in ["A", "T", "G", "C"] for a in alt_alleles if a == b]
levels = sorted(set(snps))
counts = [snps.count(b) for b in levels]
print(f"levels {' '.join(levels)} counts {' '.join(map(str, counts))}")
# plot() of a factor draws one bar for each level.
def bars(order):
    return bl.layered_plot(pd.DataFrame({"ALT": snps}), {
        "x": "ALT", "x_levels": list(order), "theme": "base", "width": 504, "height": 504,
        "xlabel": "", "ylabel": "", "legend": False, "layers": [{"geom": "bar"}],
    })

bl.save_svg(bars(levels), "snps.svg")
# Levels in the order of their counts, from the rarest base to the commonest.
ordered = [levels[i] for i in sorted(range(len(levels)), key=lambda i: counts[i])]
bl.save_svg(bars(ordered), "snps_ordered.svg")
print(f"ordered levels {' '.join(ordered)}")

# Pick values by row and column.
# R counts rows and columns from 1, pandas' iloc from 0: R's variants[2, 4] is iloc[1, 3].
na = lambda x: "NA" if pd.isna(x) else x
print(f"[1, 1] {variants.iloc[0, 0]}")
print(f"[2, 4] {na(variants.iloc[1, 3])}")
print(f"[801, 29] {variants.iloc[800, 28]}")
print(f"first four sample_id {' '.join(variants['sample_id'].head(4))}")
ten = variants.head(10)[["REF", "ALT"]]
print(f"first ten REF>ALT {' '.join(f'{r.REF}>{r.ALT}' for r in ten.itertuples())}")
ref_a = variants[variants["REF"] == "A"]
print(f"REF A rows {len(ref_a)}, first positions {' '.join(map(str, ref_a['POS'].head(6)))}")
SRR2584863_variants = variants[variants["sample_id"] == "SRR2584863"]
print(f"SRR2584863 dim {SRR2584863_variants.shape[0]} {SRR2584863_variants.shape[1]}")

# Change a value's type.
# A list of text stays text until it is turned into numbers; "X" is not a number.
snp_chromosomes_2 = ["3", "11", "X", "6"]
as_numbers = pd.to_numeric(pd.Series(snp_chromosomes_2), errors="coerce")
print(f"as numbers {' '.join('NA' if pd.isna(x) else str(int(x)) for x in as_numbers)}")
snp_positions_2 = [int(p) for p in ["8762685", "66560624", "67545785", "154039662"]]
print(f"positions as numbers {' '.join(map(str, snp_positions_2))}")
# R's as.numeric() of a factor gives each value's level number, counted from 1.
codes = [levels.index(s) + 1 for s in snps]
print(f"level numbers {' '.join(map(str, codes[:6]))}")

# Sort the rows.
print(f"max DP {variants['DP'].max()}")
rising = variants.sort_values("DP", kind="stable")
print(f"lowest DP {' '.join(map(str, rising['DP'].head(6)))}")
falling = variants.sort_values("DP", ascending=False, kind="stable")
print(f"highest DP {' '.join(map(str, falling['DP'].head(6)))}")

# Rename a column and save.
renamed = variants.rename(columns={"sample_id": "strain"})
print(f"first columns {' '.join(renamed.columns[:3])}")
SRR2584863_variants[["POS", "sample_id", "REF", "ALT", "DP"]].to_csv("SRR2584863_variants.csv", index=False)

# Read the samples' spreadsheet.
# BioLang reads the workbook, so pandas needs no Excel reader of its own.
Ecoli_metadata = bl.read_excel("data/Ecoli_metadata.xlsx").to_pandas()
print(f"metadata dim {Ecoli_metadata.shape[0]} {Ecoli_metadata.shape[1]}")
cit = sorted(Ecoli_metadata["cit"].unique())
print(f"cit levels {' '.join(cit)} counts {' '.join(str((Ecoli_metadata['cit'] == c).sum()) for c in cit)}")
print(f"[7, 7] {Ecoli_metadata.iloc[6, 6]}")
print(f"median genome_size {Ecoli_metadata['genome_size'].median()}")
solution = Ecoli_metadata.rename(columns={"sample": "sample_id"})
solution["genome_size_bp"] = (solution["genome_size"] * 1000000).round().astype(int)
solution[["sample_id", "generation", "cit", "genome_size_bp"]].to_csv("exercise_solution.csv", index=False)
print("saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg")
