# The plots tutorial with pandas and Matplotlib: the expected output.
# https://biolang.dev/docs/tutorials/visualization.html
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Step 1: read the results for every gene
results = pd.read_csv("data/steroid_results.csv")
print(f"genes {len(results)}")

# Step 2: draw a histogram of the changes
small = results[results["log2fc"].abs() < 1]
print(f"less than doubled or halved {len(small)}")
figure, axes = plt.subplots()
axes.hist(results["log2fc"], bins=20)
axes.set(title="Most genes hardly change", xlabel="Value", ylabel="Count")
figure.savefig("out/biopython-histogram.svg")

# Step 3: draw a volcano plot
certain = results["padj"] < 0.05
up = certain & (results["log2fc"] >= 1)
down = certain & (results["log2fc"] <= -1)
print(f"up {up.sum()}, down {down.sum()}")
figure, axes = plt.subplots()
axes.scatter(results["log2fc"], -np.log10(results["padj"]), s=6, c=np.select([up, down], ["tab:red", "tab:blue"], "grey"))
axes.axhline(-np.log10(0.05), lw=0.5)
axes.axvline(-1, lw=0.5)
axes.axvline(1, lw=0.5)
axes.set(title="With the steroid, against without", xlabel="log2fc", ylabel="-log10(padj)")
figure.savefig("out/biopython-volcano.svg")

# Step 4: draw a heatmap of the top genes
levels = pd.read_csv("data/steroid_levels.csv", index_col="gene")
scores = levels.sub(levels.mean(axis=1), axis=0).div(levels.std(axis=1), axis=0)
print(scores.index[0], *(f"{z:.2f}" for z in scores.iloc[0]))
figure, axes = plt.subplots()
figure.colorbar(axes.imshow(scores, aspect="auto"))
axes.set_xticks(range(8), scores.columns, rotation=45, ha="right")
axes.set_yticks(range(20), scores.index)
axes.set_title("The top 20 genes")
figure.savefig("out/biopython-heatmap.svg")

# Step 5: look at one gene
row = levels.loc["PER1"]
groups = {group: row[row.index.str.startswith(group)] for group in ["untreated", "treated"]}
for group, values in groups.items():
    print(f"PER1 {group}: median {values.median():.2f}")
figure, axes = plt.subplots()
axes.boxplot(list(groups.values()), tick_labels=list(groups))
for place, values in enumerate(groups.values(), start=1):
    axes.scatter([place] * 4, values)
axes.set(title="PER1", ylabel="level")
figure.savefig("out/biopython-boxplot.svg")
