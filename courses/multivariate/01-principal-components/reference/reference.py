"""The lesson in Python, written by us: principal components, with numpy, pandas and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def draw(file, xlabel=None, ylabel=None, size=(4.8, 3.4)):
    plt.gcf().set_size_inches(*size)
    if xlabel is not None:
        plt.xlabel(xlabel)
        plt.ylabel(ylabel)
    plt.tight_layout()
    plt.savefig(file)
    plt.close()


def coloured(x, y, groups, colours=None):
    for i, g in enumerate(sorted(set(groups))):
        plt.scatter(x[groups == g], y[groups == g], s=12, alpha=0.7, label=str(g), color=colours[i] if colours else None)


def components(rows):
    """The sign of a component means nothing. Here the largest loading of each is above zero."""
    standard = ((rows - rows.mean()) / rows.std()).to_numpy()
    _, size, loadings = np.linalg.svd(standard, full_matrices=False)
    loadings = loadings.T * np.where(loadings.max(1) >= -loadings.min(1), 1, -1)
    return {"names": list(rows.columns), "percent": 100 * size ** 2 / (size ** 2).sum(), "sd": size / np.sqrt(len(rows) - 1), "loadings": loadings, "scores": standard @ loadings}


def write_loadings(found, file):
    t = pd.DataFrame(found["loadings"], columns=[f"PC{i + 1}" for i in range(len(found["names"]))])
    t.insert(0, "variable", found["names"])
    t.to_csv(file, index=False)


def scree(found, file):
    plt.plot(range(1, len(found["percent"]) + 1), found["percent"], marker="o")
    draw(file, "component", "variance explained (%)")


def biplot(found, groups, file):
    """Points are animals, arrows are measurements. The arrows are three times as long as the loadings, to be seen at all."""
    coloured(found["scores"][:, 0], found["scores"][:, 1], groups.to_numpy())
    for name, (x, y) in zip(found["names"], 3 * found["loadings"][:, :2]):
        plt.annotate("", xy=(x, y), xytext=(0, 0), arrowprops={"arrowstyle": "->"})
        plt.text(x, y, name)
    plt.legend(title="group")
    draw(file, "PC1", "PC2", (6.2, 4.2))


def bars(found, file):
    k = len(found["names"])
    for j in range(k):
        own = found["loadings"][::-1, j]
        plt.subplot((k + 1) // 2, 2, j + 1, title=f"PC{j + 1}")
        plt.barh(found["names"][::-1], np.abs(own), color=np.where(own < 0, "tab:blue", "tab:orange"))
    draw(file, size=(6.4, 6))


def between(values, groups):
    """The part of a component that lies between the groups: 1 means the groups explain it fully."""
    v = pd.Series(values)
    return ((v.groupby(groups.to_numpy()).transform("mean") - v.mean()) ** 2).sum() / ((v - v.mean()) ** 2).sum()


# Look at the measurements
finches = pd.read_csv("data/finches_hybridisation.csv")
measures = ["weight", "wing", "tarsus", "blength", "bdepth", "bwidth"]
coloured(finches["blength"], finches["weight"], finches["category"])
plt.legend(title="category")
draw("beaks.svg", "beak length (mm)", "weight (g)")
kinds = sorted(finches["category"].unique())
plt.boxplot([finches["weight"][finches["category"] == k] for k in kinds], tick_labels=kinds)
draw("weights.svg", "", "weight (g)")
means = finches.groupby("category")[measures].mean()
means.insert(0, "birds", finches["category"].value_counts())
means.reset_index().to_csv("means.csv", index=False)

# Find the components
birds = components(finches[measures])
pd.DataFrame({"component": [f"PC{i}" for i in range(1, 7)], "sd": birds["sd"], "percent": birds["percent"]}).to_csv("variance.csv", index=False)
scree(birds, "scree.svg")

# What is each component made of?
write_loadings(birds, "loadings.csv")
biplot(birds, finches["category"], "biplot.svg")
bars(birds, "bars.svg")

# Which component separates the species?
pd.DataFrame([{"component": f"PC{j + 1}", "between": 100 * between(birds["scores"][:, j], finches["category"])} for j in range(6)]).to_csv("between.csv", index=False)

# Do the same for penguins
sizes = ["bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g"]
penguins = pd.read_csv("data/penguins.csv", encoding="utf-8-sig").dropna(subset=sizes)
cold = components(penguins[sizes])
pd.DataFrame([{"component": f"PC{j + 1}", "percent": cold["percent"][j], "between": 100 * between(cold["scores"][:, j], penguins["species"])} for j in range(4)]).to_csv("penguins.csv", index=False)
write_loadings(cold, "penguin-loadings.csv")
for i, (a, b) in enumerate([(a, b) for a in range(4) for b in range(a + 1, 4)]):
    plt.subplot(2, 3, i + 1, xlabel=sizes[a], ylabel=sizes[b])
    plt.scatter(penguins[sizes[a]], penguins[sizes[b]], s=8, alpha=0.5)
draw("penguin-pairs.svg", size=(7.6, 4.6))
scree(cold, "penguin-scree.svg")
biplot(cold, penguins["species"], "penguin-biplot.svg")
bars(cold, "penguin-bars.svg")
