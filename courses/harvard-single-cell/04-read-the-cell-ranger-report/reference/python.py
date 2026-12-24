# Judge two samples by Cell Ranger's own numbers. The first figure is the course's own code.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

# Read the two reports.
samples = ["ctrl", "stim"]
reports = {s: pd.read_csv(f"data/{s}_metrics_summary.csv", dtype=str).iloc[0] for s in samples}
metrics = pd.DataFrame(reports).apply(lambda column: column.str.replace("[,%]", "", regex=True).astype(float))
print(metrics)
metrics.rename_axis("metric").to_csv("metrics.csv")

# Compare them with the usual limits.
least = {"Estimated Number of Cells": 500, "Mean Reads per Cell": 20000, "Valid Barcodes": 75, "Q30 Bases in Barcode": 75, "Q30 Bases in RNA Read": 75, "Q30 Bases in UMI": 75, "Reads Mapped to Genome": 85}
judged = pd.DataFrame({"least": least})
for s in samples:
    judged[s] = np.where(metrics.loc[judged.index, s] >= judged.least, "yes", "no")
print(judged)
judged.rename_axis("metric").to_csv("judged.csv")

# See where the reads fall.
names = ["Exonic", "Intergenic", "Intronic"]
regions = pd.DataFrame({r: metrics.loc[f"Reads Mapped Confidently to {r} Regions"] for r in names})
print(regions)
figure, axis = plt.subplots(figsize=(6, 4), layout="constrained")
regions.plot(kind="barh", stacked=True, ax=axis)
axis.set_xlabel("Percentage of Reads")
axis.set_ylabel("Sample")
axis.set_title("Percent of Reads Mapped to Each Region")
axis.legend(title="Region", loc="upper center", bbox_to_anchor=(0.5, -0.15))
figure.savefig("regions.svg")

# Rank the barcodes.
figure, axis = plt.subplots(figsize=(6, 4), layout="constrained")
rows = []
for s in samples:
    totals = np.sort(sc.read_10x_mtx(f"data/{s}_raw_feature_bc_matrix").X.sum(axis=1).A1)[::-1]
    totals = totals[totals > 0]
    print(s, len(totals), "barcodes with a count,", (totals >= 500).sum(), "with at least 500")
    rows.append({"sample": s, "barcodes": len(totals), "highest": int(totals[0])})
    changes = np.flatnonzero(np.r_[True, np.diff(totals) != 0])
    changes = np.union1d(changes, len(totals) - 1)
    axis.loglog(changes + 1, totals[changes], label=s)
axis.set(xlabel="Barcodes, most counts first", ylabel="UMI counts")
axis.legend(title="sample")
figure.savefig("ranks.svg")
pd.DataFrame(rows).to_csv("ranks.csv", index=False)
