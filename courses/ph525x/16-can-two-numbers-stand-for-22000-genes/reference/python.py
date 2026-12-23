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

    def below(self, n):
        """A whole number below n: as many random bits as n needs, again until they are below it."""
        need = int(n - 1).bit_length()
        while True:
            value = 0
            for _ in range(need // 16 + 1):
                value = value * 65536 + (int(self.bits.random_raw()) >> 16)
            value &= 2**need - 1
            if value < n:
                return value

    def sample(self, values, size):
        """R's sample(): what is drawn leaves the pool, and the last one takes its place."""
        pool, picked = list(values), []
        for left in range(len(pool), len(pool) - size, -1):
            k = self.below(left)
            picked.append(pool[k])
            pool[k] = pool[left - 1]
        return np.array(picked)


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


def picture(file, draw, size=(7, 5)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    draw(ax)
    fig.savefig(file)


def turned(v):
    """The sign of a component means nothing: here its first sample is positive."""
    return v * np.sign(v[..., :1])


def dots(ax, values, ylabel, **options):
    ax.plot(range(1, len(values) + 1), values, "o", color="black", fillstyle="none")
    ax.set(xlabel="component", ylabel=ylabel, **options)


# Let the SVD find the rotation.
# R's mvrnorm: normal numbers stretched along the two diagonals, whose variances are 1.95 and 0.05.
along, across = np.sqrt([[1.95], [0.05]]) * RandomR(1).normal(200).reshape(2, 100) / np.sqrt(2)
y = np.array([along - across, along + across])
u, d, vt = np.linalg.svd(y, full_matrices=False)
print("the rotation times the square root of 2, without signs: " + " ".join(f"{abs(x) * np.sqrt(2):.3f}" for x in u.ravel()))
twins = d[:, None] * turned(vt)
picture("twins.svg", lambda ax: (ax.plot(*twins, "o", color="black", fillstyle="none"), ax.set(xlim=(-3, 3), ylim=(-3, 3), xlabel="PC1", ylabel="PC2")))
print(f"the first component holds {d[0]**2 / (d**2).sum() * 100:.1f}% of the sum of squares")

# Rebuild 500 genes from their components.
table, tissue = r_objects("data/tissuesGeneExpression.rda", "e", "tissue")
e, tissue = table.to_numpy(), np.array(tissue)
genes = e[RandomR(1).sample(range(len(e)), 500)]
Y = (genes - genes.mean(axis=1, keepdims=True)) / genes.std(axis=1, ddof=1, keepdims=True)
U, D, Vt = np.linalg.svd(Y, full_matrices=False)


def error(k):
    return Y - (U[:, :k] * D[:k]) @ Vt[:k]


said = ["none" if np.abs(error(k)).max() < 1e-10 else np.abs(error(k)).max() for k in (189, 185)]
print(f"largest error with 189 components: {said[0]}; with 185: {said[1]}")
share = D**2 / (D**2).sum() * 100
picture("singular_values.svg", lambda ax: dots(ax, D, "singular value"))
picture("explained.svg", lambda ax: dots(ax, share, "percent of the variability"))
picture("explained_total.svg", lambda ax: (ax.plot(range(1, 190), share.cumsum(), color="black"), ax.set(ylim=(0, 100), xlabel="components", ylabel="percent of the variability")))
residuals = error(95)
picture("residuals.svg", lambda ax: (ax.boxplot(residuals, whis=(0, 100), widths=0.8, medianprops={"color": "black"}), ax.set(ylim=np.quantile(Y, (0.01, 0.99)), xlabel="sample"), ax.set_xticks(range(20, 190, 20), range(20, 190, 20))))
lost = residuals.var() / Y.var()
print(f"first component {share[0]:.1f}%, first ten {share[:10].sum():.1f}%; with 95 components {lost * 100:.1f}% is lost, from D {share[95:].sum():.1f}%")

# See what repeated columns do.
r = RandomR(1)


def first_share(columns):
    x = r.normal(100)
    d = np.linalg.svd(x[:, None] + 0.01 * r.normal(100 * columns).reshape(columns, 100).T, compute_uv=False)
    return d[0] ** 2 / (d**2).sum()


two, many = first_share(2), first_share(25)
print(f"first component of 2 equal columns: {two * 100:.4f}%, of 25: {many * 100:.4f}%")

# Draw a map of the samples.
chosen = np.isin(tissue, ["kidney", "colon", "liver"])
mat, group = e[:, chosen], tissue[chosen]
_, d, vt = np.linalg.svd(mat - mat.mean(axis=1, keepdims=True), full_matrices=False)
pc = d[:, None] * turned(vt)


def tissue_map(file, a, b, xlabel, ylabel):
    def draw(ax):
        for name, colour in zip(("colon", "kidney", "liver"), ("black", "C1", "C2")):
            ax.plot(a[group == name], b[group == name], "o", color=colour, label=name)
        ax.legend()
        ax.set(xlabel=xlabel, ylabel=ylabel)
    picture(file, draw, (5.25, 5.25))


tissue_map("map.svg", pc[0], pc[1], "PC1", "PC2")
explained = d**2 / (d**2).sum()
picture("explained_tissues.svg", lambda ax: dots(ax, explained, "share of the variability"))
tissue_map("map_3_4.svg", pc[2], pc[3], "PC3", "PC4")
print("{} samples; components 1 and 2 hold {:.1f}% and {:.1f}%, 3 and 4 {:.1f}% and {:.1f}%".format(len(group), *explained[:4] * 100))

# Draw it from the distances alone.
# Classical scaling: the squared distances, centred by rows and columns, taken apart into directions.
true = pdist(mat.T)
squares = squareform(true) ** 2
centred = -(squares - squares.mean(axis=0) - squares.mean(axis=1, keepdims=True) + squares.mean()) / 2
values, vectors = np.linalg.eigh(centred)
mds = turned(vectors.T[::-1][:2]) * np.sqrt(values[::-1][:2, None])
tissue_map("map_distances.svg", *mds, "First dimension", "Second dimension")
fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
for i, ax in enumerate(axes):
    ax.plot(mds[i], pc[i], "o", color="black", fillstyle="none")
    ax.axline((0, 0), slope=1, color="black", linewidth=1)
    ax.set(title=f"PC {i + 1}", xlabel="from the distances", ylabel="from the SVD")
fig.savefig("same_map.svg")
print(f"largest difference between the two maps: {'none' if np.abs(mds - pc[:2]).max() < 1e-6 else 'some'}")
correlation = np.corrcoef(true, pdist(pc[:2].T))[0, 1]
print(f"correlation of the distances on the map with the true ones: {correlation:.3f}")

# Save the results.
samples = [name.removesuffix(".CEL.gz") for name in table.indexes["dim_1"][chosen]]
pd.DataFrame({"component": range(1, 21), "d": D[:20], "percent": share[:20], "total": share.cumsum()[:20]}).to_csv("components.csv", index=False)
pd.DataFrame({"sample": samples, "tissue": group, "PC1": pc[0], "PC2": pc[1], "PC3": pc[2], "PC4": pc[3]}).to_csv("map.csv", index=False)
pd.DataFrame([("lost with 95 components", lost), ("2 equal columns", two), ("25 equal columns", many), ("component 1 of the tissues", explained[0]), ("component 2 of the tissues", explained[1]), ("correlation of the distances", correlation)],
             columns=["what", "value"]).to_csv("answers.csv", index=False)
print("saved components.csv map.csv answers.csv")
