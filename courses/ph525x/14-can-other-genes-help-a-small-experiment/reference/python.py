"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import warnings

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdata.conversion import SimpleConverter
from rdata.parser import parse_file
from scipy.optimize import brentq
from scipy.special import digamma, polygamma
from scipy.stats import false_discovery_control, t, ttest_ind

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


def pairs(cell):
    """The names and values of an R pairlist."""
    while cell is not None and cell.info.type.name == "LIST":
        name = cell.tag if cell.tag.value is not None else cell.tag.referenced_object
        yield name.value.value.decode(), cell.value[0]
        cell = cell.value[1]


def expression_set(path):
    """The values and the sample table of a Bioconductor ExpressionSet: the parts the rdata package can turn into Python."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parts = dict(pairs(parse_file(path).object.value[0].attributes))
        env = parts["assayData"].value
        cells = [env.frame, *(env.hash_table.value if env.hash_table.info.type.name == "VEC" else [])]
        exprs = next(v for cell in cells for name, v in pairs(cell) if name == "exprs")
        return SimpleConverter().convert(exprs).to_pandas(), SimpleConverter().convert(parts["phenoData"]).data


def picture(file, xlabel, ylabel, draw):
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    draw(ax)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    fig.savefig(file)


# Test every gene.
values, samples = expression_set("data/rma95.rda")
one, two = values.iloc[:, :3], values.iloc[:, 3:]
genes = pd.DataFrame({"difference": two.mean(axis=1) - one.mean(axis=1), "p": ttest_ind(two, one, axis=1).pvalue})
spike = genes.index.isin(samples.columns)
colours = np.where(spike, "dodgerblue", np.where(genes.p < 0.01, "red", "black"))
print(f"{len(genes)} genes, {spike.sum()} of them changed by the experimenters")


def volcano(p, top):
    def draw(ax):
        ax.scatter(genes.difference, -np.log10(p), s=12, c=colours)
        ax.axhline(2, color="black", linestyle="dashed", linewidth=1)
        for x in (-0.2, 0.2):
            ax.axvline(x, color="black", linestyle="dashed", linewidth=1)
        ax.set(xlim=(-1, 1), ylim=(0, top))
    return draw


def report(p):
    found = (false_discovery_control(p)[spike] < 0.05).sum()
    top = spike[np.argsort(p, kind="stable")[:10]].sum()
    return found, top


picture("volcano.png", "difference in means", "−log10(p-value)", volcano(genes.p, 4.5))
found, top = report(genes.p)
print(f"t-test: {found} of 16 found at an FDR of 5%, smallest p-value {genes.p.min():.1e}")
print(f"among its ten smallest p-values: {top} changed, {10 - top} not")

# Look at the standard deviations.
genes["sd"] = np.sqrt((one.var(axis=1) + two.var(axis=1)) / 2)


def deviations(ax):
    ax.scatter(genes.sd, -np.log10(genes.p), s=12, c=colours)
    ax.set_xscale("log")


picture("deviations.png", "estimate of standard deviation", "−log10(p-value)", deviations)
wrong = genes[(genes.p.rank() <= 10) & ~spike]
print(f"SD: median of all genes {genes.sd.median():.3f}, of the {len(wrong)} false ones {wrong.sd.median():.3f}")

# Pull the variances towards a common value.
# Smyth (2004): the mean and the spread of the log variances give s0 and its degrees of freedom d0.
d = 4
e = np.log(genes.sd**2) - digamma(d / 2) + np.log(d / 2)
d0 = 2 * brentq(lambda x: polygamma(1, x) - (e.var() - polygamma(1, d / 2)), 1e-3, 1e6)
s0 = np.sqrt(np.exp(e.mean() + digamma(d0 / 2) - np.log(d0 / 2)))
print(f"common value s0: {s0:.4f}, with the weight of {d0:.2f} degrees of freedom; each gene has 4")
genes["sd_after"] = np.sqrt((d0 * s0**2 + d * genes.sd**2) / (d0 + d))
bins = pd.cut(genes.sd**2, np.linspace(0, 0.2, 40), labels=False)
first = genes[bins.notna()].groupby(bins.dropna()).head(1).sort_values("sd")
shrunk = pd.DataFrame({"before": first.sd**2, "after": first.sd_after**2})


def shrinkage(ax):
    ax.plot([shrunk.before, shrunk.after], [[0.1] * len(shrunk), [0.9] * len(shrunk)], color="black", linewidth=1)
    ax.set(xlim=(0, 0.21), ylim=(0, 1), yticks=(0.1, 0.9), yticklabels=("before", "after"))


picture("shrinkage.svg", "variance estimates", "", shrinkage)
for gene in (shrunk.index[0], shrunk.index[-1]):
    print(f"variance of {gene}: {shrunk.before[gene]:.5f} before, {shrunk.after[gene]:.5f} after")

# Test with the better variances.
statistic = genes.difference / (genes.sd_after * np.sqrt(2 / 3))
genes["p_after"] = 2 * t.sf(statistic.abs(), d + d0)
picture("volcano_moderated.png", "difference in means", "−log10(p-value)", volcano(genes.p_after, 5))
found2, top2 = report(genes.p_after)
print(f"moderated t-test: {found2} of 16 found at an FDR of 5%")
print(f"among its ten smallest p-values: {top2} changed, {10 - top2} not")

# Save the results.
genes[spike][["difference", "sd", "p", "sd_after", "p_after"]].to_csv("changed.csv", index_label="gene")
shrunk.to_csv("shrunk.csv", index_label="gene")
pd.DataFrame([("found by the t-test", found), ("true among its first ten", top), ("found by the moderated t-test", found2), ("true among its first ten, moderated", top2), ("common SD", s0), ("its degrees of freedom", d0)],
             columns=["what", "value"]).to_csv("answers.csv", index=False)
print("saved changed.csv shrunk.csv answers.csv")
