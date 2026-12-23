"""The same analysis in Python: how much each gene varies from PyDESeq2, the rest with numpy and scipy.

Biopython has no RNA-seq tools. PyDESeq2 has no likelihood ratio test and no rlog, and scipy builds
trees only by joining, so the test and the dividing tree are written out here, and vst takes rlog's place.
"""
import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy.special import gammaln
from scipy.stats import chi2, false_discovery_control

LEVELS = ["control", "knockdown", "overexpression"]


def deviance(counts, size, dispersion, groups):
    """Minus twice the log likelihood of each gene when every group has its own mean, by Newton steps."""
    total = np.zeros(len(counts))
    r = 1 / dispersion[:, None]
    for g in np.unique(groups):
        k, s = counts[:, groups == g], size[groups == g]
        eta = np.log(np.maximum((k / s).mean(axis=1), 1e-8))[:, None]
        for _ in range(60):
            mu = s * np.exp(eta)
            slope = ((k - mu) / (1 + mu / r)).sum(axis=1, keepdims=True)
            curve = (mu * (1 + k / r) / (1 + mu / r) ** 2).sum(axis=1, keepdims=True)
            eta = eta + np.clip(slope / np.maximum(curve, 1e-300), -2, 2) * (k.sum(axis=1, keepdims=True) > 0)
        mu = s * np.exp(eta)
        total += (gammaln(k + r) - gammaln(r) - gammaln(k + 1) + k * np.log(mu / (mu + r))
                  - r * np.log1p(mu / r)).sum(axis=1)
    return -2 * total


def divide(apart, members):
    """Split a group in two, as DIANA does: the member farthest from the rest leaves, and those nearer to the
    leavers than to the rest follow."""
    rest, left = list(members), []
    while len(rest) > 1:
        gain = apart[np.ix_(rest, rest)].sum(axis=1) / (len(rest) - 1)
        if left:
            gain = gain - apart[np.ix_(rest, left)].mean(axis=1)
        best = int(np.flatnonzero(gain >= gain.max() - 1e-12)[0])
        if left and gain[best] <= 1e-12:
            break
        left.append(rest.pop(best))
    return rest, left


if __name__ == "__main__":
    counts = pd.read_csv("data/GSE50499_GEO_Ceman_counts.txt.gz", sep="\t", index_col=0)
    samples = pd.DataFrame({"group": ["knockdown"] * 2 + ["overexpression"] * 3 + ["control"] * 3},
                           index=counts.columns)
    work = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~group", inference=work, quiet=True)
    dds.deseq2()

    # Test all three groups at once.
    groups = samples["group"].to_numpy()
    usable = counts.sum(axis=1).to_numpy() > 0
    k, size = counts.to_numpy(float)[usable], dds.obs["size_factors"].to_numpy()
    dispersion = dds.var["dispersions"].to_numpy(float)[usable]
    stat = deviance(k, size, dispersion, np.zeros(8)) - deviance(k, size, dispersion, groups)
    found = pd.DataFrame({"gene": counts.index[usable], "stat": stat, "pvalue": chi2.sf(stat, 2)})
    # As DESeq2: genes too low to reach significance are left out of the adjustment, here those with a
    # missing padj in PyDESeq2's own test.
    test = DeseqStats(dds, contrast=["group", "overexpression", "control"], alpha=0.05, inference=work, quiet=True)
    test.summary()
    tested = test.results_df["padj"].notna().to_numpy()[usable]
    found.loc[tested, "padj"] = false_discovery_control(found.loc[tested, "pvalue"])
    changed = found[found["padj"] < 0.05].sort_values("padj", kind="stable")
    print(f"change in some group: {len(changed)} genes")

    # Compare with the two pairwise tests.
    for level in ["overexpression", "knockdown"]:
        if level == "knockdown":
            test = DeseqStats(dds, contrast=["group", level, "control"], alpha=0.05, inference=work, quiet=True)
            test.summary()
        own = test.results_df.index[test.results_df["padj"] < 0.05]
        print(f"{level}: {len(own)} genes, {own.isin(changed['gene']).sum()} of them in the list")

    # Take the levels of the 1000 surest genes.
    dds.vst()
    level = pd.DataFrame(dds.layers["vst_counts"].T, index=counts.index).loc[changed["gene"][:1000]]
    means = pd.DataFrame({g: level.loc[:, groups == g].mean(axis=1) for g in LEVELS})

    # Group the genes by the shape of their change.
    m = means.to_numpy()
    order = np.sign(np.stack([m[:, 0] - m[:, 1], m[:, 0] - m[:, 2], m[:, 1] - m[:, 2]], axis=1))
    apart = (1 - order @ order.T / 3) ** 2
    first, open_groups, cuts = np.zeros(len(m)), [list(range(len(m)))], []
    while open_groups:
        members = open_groups.pop()
        height = apart[np.ix_(members, members)].max()
        if height == 0:
            continue
        sides = divide(apart, members)
        cuts.append((height, sides))
        for side in sides:
            if len(side) == 1:
                first[side] = height
            else:
                open_groups.append(side)
    cut = 1 - first.mean() / apart.max()
    print(f"cut at {cut:.4f}")
    group = np.zeros(len(m), int)
    for number, (height, sides) in enumerate(cuts, 1):
        if height > cut:
            group[sides[1]] = number
    means["group"] = pd.factorize(group)[0] + 1
    names = means[LEVELS].apply(lambda g: " < ".join(sorted(LEVELS, key=lambda c: g[c])), axis=1)
    for g, own in means.groupby("group"):
        print(f"group {g}: {len(own)} genes")
        for name, n in names[own.index].value_counts().sort_index().items():
            print(f"  {name}: {n}")

    # Plot each group.
    z = means[LEVELS].sub(means[LEVELS].mean(axis=1), axis=0).div(means[LEVELS].std(axis=1), axis=0)
    spread = np.random.default_rng(1)
    figure, panels = plt.subplots(2, 2, figsize=(8, 6), sharex=True, sharey=True)
    for g, axes in enumerate(panels.flat, 1):
        own = z[means["group"] == g].to_numpy()
        axes.plot(range(3), own.T, color="#F8766D", alpha=0.1, linewidth=1)
        axes.boxplot(own, positions=range(3), widths=0.75, showfliers=False,
                     **{f"{part}props": {"color": "#F8766D"} for part in ["box", "whisker", "cap", "median"]})
        axes.scatter(np.tile(np.arange(3), len(own)) + spread.uniform(-0.15, 0.15, own.size), own.ravel(),
                     s=6, alpha=0.4, color="#F8766D")
        axes.plot(range(3), own.mean(axis=0), color="#F8766D", linewidth=2)
        axes.set_title(f"Group {g}: {len(own)} genes", fontsize=10)
        axes.set_xticks(range(3), LEVELS)
    figure.supylabel("Z-score of gene abundance", fontsize=10)
    figure.tight_layout()
    figure.savefig("patterns.png", dpi=100)

    # Save the results.
    found.to_csv("any.csv", index=False)
    means.rename_axis("gene").to_csv("patterns.csv")
    print("saved any.csv, patterns.csv and the plot")
