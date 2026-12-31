# How similar are the open regions of twenty fetal tissues?
from pathlib import Path

import bioframe as bf
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA



def read_bed(name):
    return pd.read_csv(f"data/{name}.bed", sep="\t", usecols=[0, 1, 2], names=["chrom", "start", "end"])


def bases(x):
    return int((x["end"] - x["start"]).sum())


def similar(a, b):
    pairs = bf.overlap(a, b, how="inner", return_overlap=True)
    shared = int((pairs["overlap_end"] - pairs["overlap_start"]).sum())
    return shared / (bases(a) + bases(b) - shared)


# How similar are two samples of the heart?
heart = read_bed("fHeart-DS16621")
print(similar(heart, read_bed("fHeart-DS15839")))

# How similar are heart and skin?
print(similar(heart, read_bed("fSkin_fibro_bicep_R-DS19745")))

# How similar is every pair of the twenty samples?
names = sorted(p.stem for p in Path("data").glob("f*.bed"))
samples = [read_bed(name) for name in names]
scores = np.array([[similar(a, b) for b in samples] for a in samples])
similarity = pd.DataFrame(scores, columns=names, index=pd.Index(names, name="sample"))
similarity.to_csv("similarity.csv", lineterminator="\n")
print(similarity.iloc[:5, :3].to_string())

# Do samples of the same tissue lie together?
pca = PCA(2)
found = pca.fit_transform(scores)
# The sign of a component is arbitrary: here fHeart-DS16621 is positive.
found = found * np.sign(found[names.index("fHeart-DS16621")])
pd.DataFrame({"sample": names, "PC1": found[:, 0], "PC2": found[:, 1]}).to_csv("components.csv", index=False, lineterminator="\n")
print(pca.explained_variance_ratio_.round(4))
tissue = [name.split("-")[0].split("_")[0] for name in names]
figure, axes = plt.subplots(figsize=(7, 5))
for one in sorted(set(tissue)):
    here = [t == one for t in tissue]
    axes.scatter(found[here, 0], found[here, 1], label=one)
axes.set(xlabel="PC1", ylabel="PC2")
axes.legend()
figure.savefig("pca.png", dpi=100)

# Which tissues are alike?
from scipy.cluster.hierarchy import dendrogram, linkage

order = dendrogram(linkage(scores, "complete"), no_plot=True)["leaves"]
figure, axes = plt.subplots(figsize=(9, 9))
axes.imshow(scores[np.ix_(order, order)], cmap="Blues")
axes.set_xticks(range(20), [names[i] for i in order], rotation=90)
axes.set_yticks(range(20), [names[i] for i in order])
figure.tight_layout()
figure.savefig("heatmap.png", dpi=100)
print([names[i] for i in order])
