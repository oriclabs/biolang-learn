# The tables tutorial with pandas, which Biopython users use for tables: the
# expected output. https://biolang.dev/docs/tutorials/tables.html
import pandas as pd

# Step 1: read the file
genes = pd.read_csv("data/expression.csv")
first = genes.iloc[0]
print(f"rows {genes.shape[0]} columns {genes.shape[1]}")
print(f"columns {', '.join(genes.columns)}")
print(f"first {first['gene']} {first['sample1']:.1f} {first['condition']}")

# Step 2: choose columns
small = genes[["gene", "sample1", "condition"]]
print(f"selected {', '.join(small.columns)}")
named = small.rename(columns={"sample1": "expression"})
print(f"renamed {', '.join(named.columns)}")

# Step 3: filter rows
print(f"control {', '.join(genes.loc[genes['condition'] == 'control', 'gene'])}")
print(f"above 10 {', '.join(genes.loc[genes['sample1'] > 10, 'gene'])}")

# Step 4: sort
for r in genes.sort_values("sample1", ascending=False).head(3).itertuples():
    print(f"{r.gene} {r.sample1:.1f}")

# Step 5: add a column
with_mean = genes.assign(mean=genes[["sample1", "sample2", "sample3"]].mean(axis=1))
for r in with_mean.head(3).itertuples():
    print(f"{r.gene} mean {r.mean:.2f}")

# Step 6: group and summarize
for name, values in with_mean.groupby("condition")["mean"]:
    print(f"{name} genes {len(values)} mean {values.mean():.2f} highest {values.max():.2f}")

# Step 7: join two tables
places = pd.DataFrame({"gene": ["BRCA1", "TP53", "EGFR"], "chromosome": ["chr17", "chr17", "chr7"]})
for r in genes.merge(places, on="gene").itertuples():
    print(f"{r.gene} {r.chromosome} {r.sample1:.1f}")
print(f"no chromosome {(~genes['gene'].isin(places['gene'])).sum()}")

# Step 8: one row for each measurement, and back
samples = ["sample1", "sample2", "sample3"]
long = genes.melt(id_vars=["gene"], value_vars=samples, var_name="sample", value_name="expression")
print(f"long rows {len(long)}")
for r in long[long["gene"] == "BRCA1"].itertuples():
    print(f"{r.gene} {r.sample} {r.expression:.1f}")
print(f"wide rows {len(long.pivot(index='gene', columns='sample', values='expression'))}")

# Step 9: put it together and save
treated = with_mean[with_mean["condition"] == "treatment"]
result = treated.sort_values("mean", ascending=False)[["gene", "mean", "pvalue"]]
result.to_csv("out/biopython-treated.csv", index=False)
saved = pd.read_csv("out/biopython-treated.csv")
print(f"saved {len(saved)} rows, highest {saved['gene'][0]}")
