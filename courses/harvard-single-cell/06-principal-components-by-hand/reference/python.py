# Principal components by hand, for four cells and two genes. The course's own code, with the tables written by us.
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA

# Make four cells.
cells = ["Cell_1", "Cell_2", "Cell_3", "Cell_4"]
expression_df = pd.DataFrame({"cells": cells, "Gene_A": [0, 12, 65, 23], "Gene_B": [4, 30, 57, 18]}).set_index("cells")
print(expression_df)


def draw(table, x, y, limits, title, labels, file, centre=None):
    sns.set(style="whitegrid")
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.scatterplot(data=table, x=x, y=y, color="cornflowerblue", ax=ax)
    ax.set_xlim(limits[0], limits[1])
    ax.set_ylim(limits[2], limits[3])
    for cell_id, row in table.iterrows():
        ax.text(x=row[x] + 1, y=row[y] + 1, s=cell_id, fontsize=9, ha="left", va="bottom")
    if centre is not None:
        ax.scatter(x=centre[0], y=centre[1], color="red")
        ax.text(x=centre[0] + 1, y=centre[1] + 1, s="New Center", color="red")
    ax.set_xlabel(labels[0])
    ax.set_ylabel(labels[1])
    ax.set_title(title)
    fig.savefig(file)
    plt.close(fig)


genes = ["Gene A", "Gene B"]
draw(expression_df, "Gene_A", "Gene_B", (-5, 80, -5, 80), "Example Expression Values from Four Cells", genes, "raw.svg")

# Move the centre to zero.
center_of_data = expression_df.mean()
print(center_of_data)
draw(expression_df, "Gene_A", "Gene_B", (-5, 80, -5, 80), "Example Expression Values from Four Cells", genes, "centre.svg", center_of_data.values)
recentered_expression_df = expression_df - center_of_data
print(recentered_expression_df)
recentered_expression_df.to_csv("centred.csv")
draw(recentered_expression_df, "Gene_A", "Gene_B", (-55, 55, -55, 55), "Example Re-centered Expression Values from Four Cells", genes, "centred.svg", (0, 0))

# Measure how the genes vary together.
cov_matrix = recentered_expression_df.cov()
print(cov_matrix)
cov_matrix.rename_axis("gene").to_csv("covariance.csv")
by_hand = (1 / (4 - 1)) * ((0 - 25) * (4 - 27.25) + (12 - 25) * (30 - 27.25) + (65 - 25) * (57 - 27.25) + (23 - 25) * (18 - 27.25))
print("by hand:", by_hand)

# Find the directions.
eig_values, eig_vectors = np.linalg.eigh(cov_matrix)
idx = np.argsort(eig_values)[::-1]
eig_values = eig_values[idx]
eig_vectors = eig_vectors[:, idx]
print(eig_values)
print(eig_vectors)
print((cov_matrix - eig_values[0] * np.identity(2)).dot(eig_vectors[:, 0]))

# Turn the cells.
pc_scores = recentered_expression_df.values.dot(eig_vectors)
pc_scores_df = pd.DataFrame(pc_scores, index=recentered_expression_df.index, columns=["PC_1", "PC_2"])
print(pc_scores_df)
pct_var_explained = (eig_values / eig_values.sum()) * 100
print(pct_var_explained)


def axis(share):
    return [f"PC {i + 1} (Variance Explained {share[i].round(2)}%)" for i in range(2)]


draw(pc_scores_df, "PC_1", "PC_2", (-55, 55, -15, 15), "PCA of Expression Values from Four Cells", axis(pct_var_explained), "by_hand.svg")

# Compare with the ready-made function.
pca_sklearn = PCA()
pc_scores_sklearn = pd.DataFrame(pca_sklearn.fit_transform(expression_df), index=expression_df.index, columns=["PC_1", "PC_2"])
print(pca_sklearn.mean_)
print(pca_sklearn.explained_variance_)
print(pca_sklearn.components_.T)
print(pc_scores_sklearn)
draw(pc_scores_sklearn, "PC_1", "PC_2", (-55, 55, -15, 15), "PCA of Expression Values from Four Cells", axis(pca_sklearn.explained_variance_ratio_ * 100), "ready_made.svg")


# For the tables, each direction is turned so that its weight for gene A is positive.
def turned(vectors):
    return vectors * np.sign(vectors[0])


def directions(values, vectors, way):
    v = turned(vectors)
    return pd.DataFrame({"what": [f"{way} PC_1", f"{way} PC_2"], "eigenvalue": values, "percent": 100 * values / values.sum(), "gene_a": v[0], "gene_b": v[1]})


pd.concat([directions(eig_values, eig_vectors, "by hand"), directions(pca_sklearn.explained_variance_, pca_sklearn.components_.T, "ready-made")]).to_csv("directions.csv", index=False)
scores = recentered_expression_df.values.dot(turned(eig_vectors))
pd.DataFrame({"cell": cells, "pc_1": scores[:, 0], "pc_2": scores[:, 1]}).to_csv("scores.csv", index=False)
