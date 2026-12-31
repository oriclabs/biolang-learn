"""The lesson in Python, written by us: k-means, with numpy, pandas, scikit-learn and matplotlib.

Run from the lesson's folder, with data/ beside it.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score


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


COLOURS = ["#2a78d6", "#1baf7a", "#eda100", "#e34948", "#4a3aa7", "#7a7a7a"]


def standard(rows):
    return ((rows - rows.mean()) / rows.std()).to_numpy()


def cluster(rows, k):
    """Numbers of clusters mean nothing, so the largest gets number 1."""
    found = KMeans(k, n_init=100, random_state=42, tol=0).fit(rows)
    order = np.argsort(-np.bincount(found.labels_), kind="stable")
    groups = np.argsort(order)[found.labels_] + 1
    centres = pd.DataFrame([{"cluster": g, "depth": own[:, 0].mean(), "length": own[:, 1].mean(), "size": len(own), "within": ((own - own.mean(0)) ** 2).sum()}
                            for g in range(1, k + 1) for own in [rows[groups == g]]])
    return {"rows": rows, "groups": groups, "centres": centres, "within": centres["within"].sum()}


def points(found):
    coloured(found["rows"][:, 0], found["rows"][:, 1], found["groups"], COLOURS)
    plt.scatter(found["centres"]["depth"], found["centres"]["length"], marker="x", s=80, color="black")


def show(found, file):
    points(found)
    plt.legend(title="cluster")
    draw(file, "depth, standardised", "length, standardised", (5.4, 3.8))


def compare(found, species, file):
    """How many animals of each species are in each cluster?"""
    t = pd.crosstab(species.to_numpy(), found["groups"]).loc[species.unique()]
    t.columns = [f"cluster_{g}" for g in t.columns]
    t.rename_axis("species").reset_index().to_csv(file, index=False)


def summed(tries, file):
    t = pd.DataFrame([{"k": k, "within": f["within"], "explained": 100 * (1 - f["within"] / tries[0]["within"]), "silhouette": silhouette_score(f["rows"], f["groups"]) if k > 1 else None}
                      for k, f in enumerate(tries, 1)])
    t.to_csv(file, index=False)
    plt.plot(t["k"], t["within"], marker="o")


# Look at the penguins
penguins = pd.read_csv("data/penguins.csv", encoding="utf-8-sig").dropna(subset=["bill_depth_mm", "bill_length_mm"])
coloured(penguins["bill_depth_mm"], penguins["bill_length_mm"], penguins["species"])
plt.legend(title="species")
draw("species.svg", "bill depth (mm)", "bill length (mm)", (5.4, 3.8))

# Make three clusters
bills = standard(penguins[["bill_depth_mm", "bill_length_mm"]])
three = cluster(bills, 3)
three["centres"].to_csv("clusters.csv", index=False)
show(three, "clusters.svg")

# Did the clusters find the species?
compare(three, penguins["species"], "species.csv")

# How many clusters are there?
tries = [cluster(bills, k) for k in range(1, 7)]
summed(tries, "numbers.csv")
draw("elbow.svg", "number of clusters", "sum of squares within clusters")
for k, found in enumerate(tries, 1):
    plt.subplot(2, 3, k, title=f"k = {k}")
    points(found)
draw("tries.svg", size=(7.6, 4.8))

# Two clusters of finches
finches = pd.read_csv("data/finch_beaks.csv", encoding="utf-8-sig")
coloured(finches["beak_depth_mm"], finches["beak_length_mm"], finches["species"])
plt.legend(title="species")
draw("finches.svg", "beak depth (mm)", "beak length (mm)", (5.4, 3.8))
beaks = standard(finches[["beak_depth_mm", "beak_length_mm"]])
two = cluster(beaks, 2)
two["centres"].to_csv("finch-clusters.csv", index=False)
show(two, "finch-clusters.svg")

# Did it work this time?
compare(two, finches["species"], "finch-species.csv")
summed([cluster(beaks, k) for k in range(1, 7)], "finch-numbers.csv")
draw("finch-elbow.svg", "number of clusters", "sum of squares within clusters")
