"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import warnings

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdata.conversion import SimpleConverter
from rdata.parser import parse_file
from scipy.spatial.distance import pdist, squareform
from scipy.stats import norm

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


class RandomR:
    """The random numbers of R's set.seed(seed): the same generator as NumPy's MT19937, begun as R begins it."""

    def __init__(self, seed):
        words = []
        for i in range(50 + 625):
            seed = (69069 * seed + 1) % 2**32
            words.append(seed)
        self.bits = np.random.MT19937()
        self.bits.state = {"bit_generator": "MT19937", "state": {"key": np.array(words[51:], dtype=np.uint32), "pos": 624}}

    def uniform(self, size):
        """R's runif()."""
        return self.bits.random_raw(size) * 2.3283064365386963e-10

    def normal(self, size):
        """R's rnorm(): two random numbers for each, sent through the normal quantiles."""
        u = self.uniform(2 * size)
        return norm.ppf((np.floor(2**27 * u[::2]) + u[1::2]) / 2**27)


def r_objects(path, *names):
    """Some of the objects of an R data file; the rdata package can't turn all of this one into Python."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found, cell = {}, parse_file(path).object
        while cell is not None and cell.info.type.name == "LIST":
            name = cell.tag.value.value.decode()
            if name in names:
                found[name] = SimpleConverter().convert(cell.value[0])
            cell = cell.value[1]
        return [found[name] for name in names]


def picture(file, draw):
    fig, ax = plt.subplots(figsize=(5.25, 5.25), layout="constrained")
    draw(ax)
    fig.savefig(file)


# Measure the distance between two points.
def triangle(ax):
    ax.plot([0, 1, 1, 0], [0, 0, 1, 0], "o-", color="black", markersize=10, linewidth=1)
    for x, y, text, size in ((0, 0.2, "$(A_x,A_y)$", 18), (1, 1.2, "$(B_x,B_y)$", 18), (-0.1, 0, "A", 24), (1.1, 1, "B", 24)):
        ax.text(x, y, text, fontsize=size, ha="center", va="center")
    ax.set(xlim=(-0.25, 1.25), ylim=(-0.25, 1.25))
    ax.axis("off")


picture("triangle.svg", triangle)
print(f"from (0, 0) to (1, 1): {np.hypot(1, 1):.4f}")

# Measure the distance between two samples.
e, tissue = (np.array(part) for part in r_objects("data/tissuesGeneExpression.rda", "e", "tissue"))
print(f"{e.shape[0]} genes, {e.shape[1]} samples of {len(set(tissue))} tissues")
to_2, to_87 = (np.sqrt(((e[:, 0] - e[:, j]) ** 2).sum()) for j in (1, 86))
print(f"{tissue[0]} to {tissue[1]}: {to_2:.2f}; {tissue[0]} to {tissue[86]}: {to_87:.2f}")
print("by matrices: " + " and ".join(f"{np.sqrt((e[:, 0] - e[:, j]) @ (e[:, 0] - e[:, j])):.2f}" for j in (1, 86)))

# Measure all distances at once.
pairs = pdist(e.T)
d = squareform(pairs)
print(f"{len(pairs)} distances; samples 1 and 2: {d[0, 1]:.2f}, 1 and 87: {d[0, 86]:.2f}")
np.fill_diagonal(d, np.nan)
names = np.unique(tissue)
between = pd.DataFrame([[np.nanmean(d[np.ix_(tissue == a, tissue == b)]) for b in names] for a in names], names, names)
same = (tissue[np.nanargmin(d, axis=1)] == tissue).sum()
print(f"the nearest sample is of the same tissue for {same} of {len(tissue)}")

# Turn two measurements into one.
# R's mvrnorm: normal numbers stretched along the two diagonals, whose variances are 1.95 and 0.05.
along, across = np.sqrt([[1.95], [0.05]]) * RandomR(1).normal(200).reshape(2, 100) / np.sqrt(2)
y = np.array([along - across, along + across])


def scatter(ax, z, xlabel, ylabel):
    ax.plot(*z, "o", color="black", fillstyle="none")
    ax.plot(*z[:, :2], "o", color="C1")
    ax.set(xlim=(-3, 3), ylim=(-3, 3), xlabel=xlabel, ylabel=ylabel)


twins = "Twin 1 (standardized height)", "Twin 2 (standardized height)"


def side_by_side(file, z):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
    scatter(axes[0], y, *twins)
    scatter(axes[1], z, "Average height", "Difference in height")
    fig.savefig(file)


picture("twins.svg", lambda ax: scatter(ax, y, *twins))
true = pdist(y.T)
print(f"first two pairs of twins: distance {true[0]:.4f}")
z = np.array([y.mean(axis=0), y[0] - y[1]])
side_by_side("average_difference.svg", z)
print(f"average and difference: distance {pdist(z.T)[0]:.4f}")

# Keep the distances with a rotation.
z = np.array([[1, 1], [1, -1]]) / np.sqrt(2) @ y
rotated = pdist(z.T)


def against(ax, other, colour):
    ax.plot(true, other, "o", color="black", fillstyle="none")
    ax.axline((0, 0), slope=1, color=colour)
    ax.set(xlabel="distance", ylabel="distance after the change")


picture("same_distances.png", lambda ax: against(ax, rotated, "C1"))
side_by_side("rotation.svg", z)
print(f"rotated: distance {rotated[0]:.4f}, largest change of any distance {round(np.abs(true - rotated).max(), 10):.0e}")

# Drop one dimension.
one = pdist(z[:1].T)
picture("one_dimension.png", lambda ax: against(ax, one, "black"))
correlation = np.corrcoef(true, one)[0, 1]
print(f"one dimension: distance {one[0]:.4f}; correlation with the true distances {correlation:.4f}")
kept = z[0].var() / z.var(axis=1).sum()
print(f"the first dimension holds {kept * 100:.1f}% of the variance")

# Save the results.
between.to_csv("tissues.csv", index_label="tissue")
pd.DataFrame({"pair": range(1, 11), "twin1": y[0, :10], "twin2": y[1, :10], "first": z[0, :10], "second": z[1, :10]}).to_csv("twins.csv", index=False)
pd.DataFrame([("samples 1 and 2", to_2), ("samples 1 and 87", to_87), ("nearest is the same tissue", same), ("twins 1 and 2", true[0]), ("twins 1 and 2 in one dimension", one[0]), ("correlation", correlation), ("variance kept", kept)],
             columns=["what", "value"]).to_csv("answers.csv", index=False)
print("saved tissues.csv twins.csv answers.csv")
