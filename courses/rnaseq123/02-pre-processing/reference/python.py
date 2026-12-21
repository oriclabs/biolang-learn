# The RNAseq123 workflow's "Data pre-processing" in Python: pandas and numpy for the counts,
# edgeR's cpm(), filterByExpr() and TMM written from their help pages and Robinson & Oshlack
# (2010), limma's leading log fold change written from plotMDS()'s help page, and matplotlib for
# the figures.
import sqlite3

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Read in the counts and samples.
files = ["GSM1545535_10_6_5_11.txt", "GSM1545536_9_6_5_11.txt", "GSM1545538_purep53.txt",
         "GSM1545539_JMS8-2.txt", "GSM1545540_JMS8-3.txt", "GSM1545541_JMS8-4.txt",
         "GSM1545542_JMS8-5.txt", "GSM1545544_JMS9-P7c.txt", "GSM1545545_JMS9-P8c.txt"]
tables = [pd.read_csv(f"data/{f}.gz", sep="\t") for f in files]
samples = [f[11:].replace(".txt", "") for f in files]
genes = tables[0]["EntrezID"].astype(str).to_numpy()
counts = np.column_stack([t["Count"].to_numpy(dtype=float) for t in tables])
group = np.array(["LP", "ML", "Basal", "Basal", "ML", "LP", "Basal", "ML", "LP"])
lane = np.array(["L004", "L004", "L004", "L006", "L006", "L006", "L006", "L008", "L008"])
with sqlite3.connect("file:data/org.Mm.eg.sqlite?mode=ro", uri=True) as db:
    symbols = dict(db.execute("SELECT g.gene_id, i.symbol FROM genes g JOIN gene_info i ON g._id = i._id").fetchall())
print(f"genes: {len(genes)}, samples: {len(samples)}")


def cpm(y, lib, log=False, prior=2.0):
    """edgeR's cpm(): with log, a prior count in proportion to each library's size."""
    if not log:
        return y / lib * 1e6
    added = prior * lib / lib.mean()
    return np.log2((y + added) / (lib + 2 * added) * 1e6)


# Transformations from the raw scale.
lib_sizes = counts.sum(axis=0)
lcpm = cpm(counts, lib_sizes, log=True)
L, M = lib_sizes.mean() * 1e-6, np.median(lib_sizes) * 1e-6
print(f"mean library size {L:.1f} million, median {M:.1f} million")
print(f"lowest log-CPM {lcpm.min():.3f}, log2(2 / L) = {np.log2(2 / L):.3f}")
print(pd.DataFrame(lcpm, columns=samples).describe().round(3))

# Remove genes that are lowly expressed.
zero = (counts == 0).all(axis=1)
print(f"genes without a read in any sample: {zero.sum()}")


def filter_by_expr(y, group, min_count=10, min_total=15, large_n=10, min_prop=0.7):
    lib = y.sum(axis=0)
    smallest = min(np.unique(group, return_counts=True)[1])
    needed = large_n + (smallest - large_n) * min_prop if smallest > large_n else smallest
    cutoff = min_count / np.median(lib) * 1e6
    above = (y / lib * 1e6 >= cutoff).sum(axis=1)
    return (above >= needed - 1e-14) & (y.sum(axis=1) >= min_total - 1e-14)


keep = filter_by_expr(counts, group)
x = counts[keep]
kept_genes = genes[keep]
print(f"genes kept: {len(x)}")
lcpm_cutoff = np.log2(10 / M + 2 / L)


def density(v):
    """A Gaussian kernel density on 512 points, with R's bw.nrd0 and cut = 3."""
    q1, q3 = np.percentile(v, [25, 75])
    bw = 0.9 * min(v.std(ddof=1), (q3 - q1) / 1.34) * len(v) ** -0.2
    grid = np.linspace(v.min() - 3 * bw, v.max() + 3 * bw, 512)
    y = np.zeros_like(grid)
    for chunk in np.array_split(v, 20):
        y += np.exp(-0.5 * ((grid[:, None] - chunk[None, :]) / bw) ** 2).sum(axis=1)
    return grid, y / (len(v) * bw * np.sqrt(2 * np.pi))



# Plot the densities before and after.
paired = ["#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6"]
kept_lcpm = cpm(x, x.sum(axis=0), log=True)
fig, axes = plt.subplots(1, 2, figsize=(8, 4))
for ax, m, title in [(axes[0], lcpm, "A. Raw data"), (axes[1], kept_lcpm, "B. Filtered data")]:
    for j, s in enumerate(samples):
        ax.plot(*density(m[:, j]), color=paired[j], lw=2, label=s)
    ax.axvline(lcpm_cutoff, ls=":", color="black")
    ax.set(ylim=(0, 0.26), title=title, xlabel="Log-cpm", ylabel="Density")
    ax.legend(frameon=False, fontsize=7, labelcolor=paired, handlelength=0)
fig.tight_layout()
fig.savefig("density.svg")
plt.close(fig)


# Normalise gene expression distributions.
def tmm(y, lib, trim_m=0.3, trim_a=0.05):
    """TMM factors (Robinson & Oshlack 2010) against the sample whose upper quartile of
    proportions is nearest the mean of all, scaled to multiply to one."""
    used = (y > 0).any(axis=1)
    q75 = np.array([np.percentile(y[used, j] / lib[j], 75) for j in range(y.shape[1])])
    ref = int(np.argmin(np.abs(q75 - q75.mean())))

    def pair(k):
        a, b = y[:, k], y[:, ref]
        both = (a > 0) & (b > 0)
        a, b = a[both], b[both]
        pa, pb = a / lib[k], b / lib[ref]
        m_ = np.log2(pa / pb)
        a_ = (np.log2(pa) + np.log2(pb)) / 2
        var = (lib[k] - a) / (lib[k] * a) + (lib[ref] - b) / (lib[ref] * b)
        if np.all(np.abs(m_) < 1e-6):
            return 1.0
        n = len(m_)
        keep_m = within(m_, n, trim_m)
        keep_a = within(a_, n, trim_a)
        k_ = keep_m & keep_a
        return 2 ** (np.sum(m_[k_] / var[k_]) / np.sum(1 / var[k_]))

    factors = np.array([pair(k) for k in range(y.shape[1])])
    return factors / np.exp(np.mean(np.log(factors)))


def within(values, n, trim):
    ranks = pd.Series(values).rank(method="average").to_numpy()
    cut = np.floor(n * trim)
    return (ranks >= cut + 1) & (ranks <= n - cut)


lib = x.sum(axis=0)
factors = tmm(x, lib)
print(pd.DataFrame({"sample": samples, "lib_size": lib, "norm_factor": factors}))
x2 = x.copy()
x2[:, 0] = np.ceil(x2[:, 0] * 0.05)
x2[:, 1] = x2[:, 1] * 5
unnormalised = cpm(x2, lib, log=True)
factors2 = tmm(x2, lib)
print(f"example factors: {np.round(factors2, 4).tolist()}")
normalised = cpm(x2, lib * factors2, log=True)
fig, axes = plt.subplots(1, 2, figsize=(8, 4))
for ax, m, title in [(axes[0], unnormalised, "A. Example: Unnormalised data"),
                     (axes[1], normalised, "B. Example: Normalised data")]:
    parts = ax.boxplot(m, patch_artist=True, tick_labels=samples)
    for patch, colour in zip(parts["boxes"], paired):
        patch.set_facecolor(colour)
    ax.set(title=title, ylabel="Log-cpm")
    ax.tick_params(axis="x", labelrotation=90)
fig.tight_layout()
fig.savefig("normalisation.svg")
plt.close(fig)

# Unsupervised clustering of samples.
norm_lcpm = cpm(x, lib * factors, log=True)
n = len(samples)
distances = np.zeros((n, n))
for a in range(n):
    for b in range(a + 1, n):
        d2 = np.sort((norm_lcpm[:, a] - norm_lcpm[:, b]) ** 2)[::-1][:500]
        distances[a, b] = distances[b, a] = np.sqrt(d2.mean())
centring = np.eye(n) - 1 / n
values, vectors = np.linalg.eigh(-0.5 * centring @ (distances ** 2) @ centring)
order = np.argsort(values)[::-1]
values, vectors = values[order], vectors[:, order]
points = vectors[:, :4] * np.sqrt(values[:4])
# R places the first sample below 0 on dimension 1 and above 0 on dimensions 2 to 4.
points *= np.sign(points[0]) * np.array([-1, 1, 1, 1])
shares = values / values[values > 0].sum()
places = pd.DataFrame({"sample": samples, "group": group, "lane": lane,
                       "dim1": points[:, 0], "dim2": points[:, 1], "dim3": points[:, 2], "dim4": points[:, 3]})
print(places)
print(f"variance explained: {np.round(shares[:4] * 100, 1).tolist()}%")
fig, axes = plt.subplots(1, 2, figsize=(8, 4))
for ax, (i, j), labels, palette, title in [
        (axes[0], (0, 1), group, {"Basal": "#E41A1C", "LP": "#377EB8", "ML": "#4DAF4A"}, "A. Sample groups"),
        (axes[1], (2, 3), lane, {"L004": "#66C2A5", "L006": "#FC8D62", "L008": "#8DA0CB"}, "B. Sequencing lanes")]:
    for k in range(n):
        ax.text(points[k, i], points[k, j], labels[k], color=palette[labels[k]], ha="center", va="center")
    pad_x = 0.1 * np.ptp(points[:, i])
    pad_y = 0.1 * np.ptp(points[:, j])
    ax.set(xlim=(points[:, i].min() - pad_x, points[:, i].max() + pad_x),
           ylim=(points[:, j].min() - pad_y, points[:, j].max() + pad_y), title=title,
           xlabel=f"Leading logFC dim {i + 1} ({round(shares[i] * 100)}%)",
           ylabel=f"Leading logFC dim {j + 1} ({round(shares[j] * 100)}%)")
fig.tight_layout()
fig.savefig("mds.svg")
plt.close(fig)

# Explore the MDS plot interactively.
fig, axes = plt.subplots(1, 2, figsize=(9, 4), gridspec_kw={"width_ratios": [3, 2]})
for g in np.unique(group):
    axes[0].scatter(points[group == g, 0], points[group == g, 1], label=g)
axes[0].set(xlabel="Dimension 1", ylabel="Dimension 2")
axes[0].legend(title="group")
axes[1].bar([str(d + 1) for d in range(n - 1)], shares[:n - 1], color="dimgrey")
axes[1].set(xlabel="Dimension", ylabel="Variance explained")
fig.tight_layout()
fig.savefig("mds_glimma.svg")
plt.close(fig)

# Save the results.
pd.DataFrame({"gene": kept_genes, "symbol": [symbols.get(g) for g in kept_genes]}).to_csv("kept.csv", index=False)
pd.DataFrame({"sample": samples, "lib_size": lib, "norm_factor": factors,
              "example_norm_factor": factors2}).to_csv("samples.csv", index=False)
pd.concat([pd.DataFrame({"gene": kept_genes}), pd.DataFrame(norm_lcpm, columns=samples)], axis=1).to_csv("log_cpm.csv", index=False)
places[["sample", "dim1", "dim2", "dim3", "dim4"]].to_csv("mds.csv", index=False)
pd.DataFrame({"dimension": [1, 2, 3, 4], "var_explained": shares[:4]}).to_csv("mds_variance.csv", index=False)
