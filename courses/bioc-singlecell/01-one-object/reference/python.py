# The same object in Python: AnnData, which Scanpy uses, holds the cells as rows.
import warnings

import matplotlib
matplotlib.use("svg")
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy.sparse import coo_matrix

warnings.filterwarnings("ignore", message="Missing constructor")
plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


# Put the parts into one object.
def sample(n):
    counts = rdata.read_rds(f"data/counts-{n}.rds")
    genes = pd.DataFrame(rdata.read_rds("data/genes.rds").listData)
    cells = pd.DataFrame(rdata.read_rds(f"data/cells-{n}.rds").listData)
    cells["size_factor"] = rdata.read_rds(f"data/size-factors-{n}.rds")
    matrix = coo_matrix((counts.x, (counts.j, counts.i)), shape=(counts.Dim[1], counts.Dim[0])).tocsr()
    positions = {name: np.asarray(v) for name, v in rdata.read_rds(f"data/reduced-{n}.rds").listData.items()}
    return ad.AnnData(matrix, obs=cells.set_index("cell", drop=False).rename_axis(None),
                      var=genes.set_index("ENSEMBL", drop=False).rename_axis(None), obsm=positions)


sce = sample(5)
print(sce)

# Look at the counts.
print(sce.X[:3, :3].toarray())
first = sce.X[0].toarray().ravel()
top = np.lexsort((np.arange(len(first)), -first))[:10]
most = pd.DataFrame({"gene": sce.var_names[top], "symbol": sce.var["SYMBOL"].iloc[top].values, "reads": first[top].astype(int)})
print(most.to_string(index=False))
most.to_csv("most.csv", index=False)
print(f"{100 * sce.X.nnz / np.prod(sce.shape):.1f}% of the table is not 0")

# Look at what is known of the cells and genes.
print(sce.obs[["cell", "barcode", "sample", "stage"]].head(3).to_string(index=False))
print(sce.var.head(3).to_string(index=False))

# Add a column.
sce.obs["my_sum"] = np.asarray(sce.X.sum(axis=1)).ravel()
cells = sce.obs[["cell", "tomato", "celltype.mapped", "size_factor", "my_sum"]].copy()
cells["tomato"] = cells["tomato"].map({True: "true", False: "false"})
cells.to_csv("cells.csv", index=False, na_rep="NA")
stages = sce.obs.groupby("stage.mapped", observed=True).size().rename("count").reset_index()
print(stages.to_string(index=False))
stages.to_csv("stages.csv", index=False)

# Draw the cells.
place = sce.obsm["pca.corrected.E8.5"]
placed = ~np.isnan(place[:, 0])
positions = pd.DataFrame({"cell": sce.obs_names, "stage": sce.obs["stage.mapped"].values, "pc1": place[:, 0], "pc2": place[:, 1]})[placed]
positions.to_csv("positions.csv", index=False)
figure, axes = plt.subplots(figsize=(7, 7))
for stage, colour in zip(sorted(positions["stage"].unique()), ["#729ECE", "#FF9E4A", "#67BF5C", "#ED665D", "#AD8BC9"]):
    these = positions[positions["stage"] == stage]
    axes.scatter(these["pc1"], these["pc2"], s=9, alpha=0.6, color=colour, label=stage, linewidths=0)
axes.set(xlabel="pca.corrected.E8.5 1", ylabel="pca.corrected.E8.5 2")
axes.legend(title="stage.mapped", frameon=False, loc="center left", bbox_to_anchor=(1, 0.5))
figure.savefig("positions.svg", bbox_inches="tight", metadata={"Date": None})

# Make an object of your own.
mine = ad.AnnData(np.array([[0.1, 0.9, 0.4], [0.7, 0.2, 0.5]]), obs=pd.DataFrame({"day": [1, 2]}, index=["a", "b"]),
                  var=pd.DataFrame(index=["Sox17", "T", "Tal1"]))
print(mine)

# Put two samples together.
combined = ad.concat([sample(5), sample(6)], merge="same")
reads = np.asarray(combined.X.sum(axis=1)).ravel()
table = pd.DataFrame({"sample": combined.obs["sample"].values, "reads": reads}).groupby("sample").agg(cells=("reads", "size"), reads=("reads", "sum"))
print(combined.shape)
table.reset_index().to_csv("combined.csv", index=False)
