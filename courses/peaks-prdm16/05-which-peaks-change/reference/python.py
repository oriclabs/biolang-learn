"""The same questions in Python: PyDESeq2 for one test and a short quasi-likelihood test for the other.

Biopython has no statistics for counts, and edgeR has no counterpart on PyPI for every system, so
the second test is written here, in the plain form of Lund and others (2012, doi:10.1515/1544-6115.1826).
"""
import dataclasses
import warnings

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from matplotlib.colors import LinearSegmentedColormap
from matplotlib_venn import venn2
from matplotlib_venn.layout.venn2 import DefaultLayoutAlgorithm
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy import cluster, optimize, special, stats
from statsmodels.nonparametric.smoothers_lowess import lowess

COLOURS = {"WT": "#2E0088", "cKO": "#EC008C"}


def parts(path, wanted):
    """Some parts of a list in an RDS file: rdata cannot turn every part of a DiffBind object into Python."""
    parsed = rdata.parser.parse_file(path, extension=".rds")
    names = rdata.conversion.convert(dataclasses.replace(parsed, object=parsed.object.attributes.value[0]))
    found = dict(zip(names, parsed.object.value))
    return {name: rdata.conversion.convert(dataclasses.replace(parsed, object=found[name])) for name in wanted}


def tree(rows):
    """Complete linkage on 1 - cosine, the correlation without the means taken off."""
    return cluster.hierarchy.linkage(rows, "complete", metric="cosine")


def pca(values, up):
    """The first two components of the samples, turned so that the first sample is at the upper left."""
    centred = values.T - values.T.mean(axis=0)
    u, s, _ = np.linalg.svd(centred, full_matrices=False)
    points = u[:, :2] * s[:2] * np.where(u[0, :2] > 0, [-1, 1], [1, -1])
    return pd.DataFrame(points, index=up, columns=["PC1", "PC2"]), 100 * s[:2] ** 2 / (s**2).sum()


def draw_pca(points, share, file):
    fig, ax = plt.subplots(figsize=(7, 5.5), layout="constrained")
    for group, colour in COLOURS.items():
        mine = points[[name.startswith(group) for name in points.index]]
        ax.scatter(mine["PC1"], mine["PC2"], color=colour, s=70, label=group)
    for name, p in points.iterrows():
        above = name.endswith("REP1")  # two samples may lie close together
        ax.annotate(name, (p["PC1"], p["PC2"]), xytext=(0, 8 if above else -14), textcoords="offset points", ha="center", fontsize=8)
    ax.margins(0.12)
    ax.set(xlabel=f"PC1 [{share[0]:.0f}%]", ylabel=f"PC2 [{share[1]:.0f}%]", title="PCA: Condition")
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    fig.savefig(file)
    plt.close(fig)


def quasi_likelihood(counts, second, depth):
    """One dispersion for all sites, a quasi-dispersion for each, drawn towards a common one, and an F test."""
    depth = depth / depth.mean()

    def means(groups, phi):
        out = np.zeros_like(counts)
        for g in groups:
            y, d = counts[:, g], depth[g]
            level = np.maximum(y.sum(axis=1) / d.sum(), 1e-10)
            for _ in range(30):
                mu = level[:, None] * d
                step = ((y - mu) / (1 + phi * mu)).sum(axis=1) / (mu / (1 + phi * mu)).sum(axis=1)
                level *= np.exp(np.clip(step, -2, 2))
            out[:, g] = level[:, None] * d
        return out

    def deviance(mu, phi):
        return 2 * (special.xlogy(counts, counts / mu) - (counts + 1 / phi) * np.log((1 + phi * counts) / (1 + phi * mu))).sum(axis=1)

    groups = [~second, second]
    seen = counts.sum(axis=1) > 0
    some = counts[seen]

    def surprise(log_phi):
        phi = np.exp(log_phi)
        mu = means(groups, phi)[seen]
        return -stats.nbinom.logpmf(some, 1 / phi, 1 / (1 + phi * mu)).sum()

    phi = np.exp(optimize.minimize_scalar(surprise, bounds=(np.log(1e-4), 0), method="bounded").x)
    full, df = deviance(means(groups, phi), phi), counts.shape[1] - 2
    # The spread of the logs gives the common value and how many degrees of freedom it is worth (Smyth 2004).
    logs = np.log(np.maximum(full[seen] / df, 1e-8)) - special.digamma(df / 2) + np.log(df / 2)
    excess = logs.var(ddof=1) - special.polygamma(1, df / 2)
    prior = 2 * optimize.brentq(lambda x: special.polygamma(1, x) - excess, 1e-3, 1e6) if excess > 0 else 1e6
    common = np.exp(logs.mean() + special.digamma(prior / 2) - np.log(prior / 2))
    moderated = (full + prior * common) / (df + prior)
    f = (deviance(means([second | ~second], phi), phi) - full) / moderated
    pvalue = np.where(seen, stats.f.sf(np.maximum(f, 0), 1, df + prior), 1.0)
    rate = [(counts[:, g].sum(axis=1) + 0.125) / depth[g].sum() for g in groups]
    return np.where(seen, np.log2(rate[1] / rate[0]), 0.0), pvalue


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    # Read the counts.
    db = parts("data/dbObj.rds", ["peaks", "class", "samples", "SN"])
    samples = list(db["samples"]["SampleID"])
    condition = np.array(db["samples"]["Condition"], dtype=str)
    # rdata gives this matrix as one long list, sample after sample; the eighth value of each holds its reads.
    reads = np.array(db["class"]).reshape(len(samples), -1)[:, 7].astype(float)
    info = pd.DataFrame({"sample": samples, "reads": reads.astype(int), "frip": np.asarray(db["SN"], dtype=float)})
    info["peak_reads"] = (info["reads"] * info["frip"]).round().astype(int)
    place = db["peaks"][0]
    print(f"{len(place)} sites in {len(samples)} samples")
    print(info.to_string(index=False))
    sites = np.arange(1, len(place) + 1)
    counts = np.column_stack([np.maximum(np.asarray(p["Reads"], float) - np.asarray(p["cReads"], float), 0) for p in db["peaks"]])
    factors = reads / reads.mean()
    scaled = counts / factors
    logs = np.log2(np.maximum(scaled, 1))

    # Compare the samples in two dimensions.
    points, share = pca(logs, samples)
    print(f"all sites: PC1 {share[0]:.1f}%, PC2 {share[1]:.1f}%")
    draw_pca(points, share, "pca.svg")

    # Draw how alike the samples are.
    alike = np.corrcoef(logs.T)
    joined = tree(alike)
    order = cluster.hierarchy.leaves_list(joined)
    fig, (top, ax) = plt.subplots(2, 1, figsize=(6.5, 7), height_ratios=[1, 4], layout="constrained")
    cluster.hierarchy.dendrogram(joined, ax=top, no_labels=True, color_threshold=0, above_threshold_color="black")
    top.axis("off")
    image = ax.imshow(alike[np.ix_(order, order)], cmap="Greens", aspect="auto")
    ax.set_xticks(range(6), [samples[i] for i in order], rotation=90)
    ax.set_yticks(range(6), [samples[i] for i in order])
    fig.colorbar(image, ax=ax, label="Correlation")
    fig.savefig("correlation.svg")
    plt.close(fig)

    # Test every site for a change.
    second = condition == "cKO"
    meta = pd.DataFrame({"condition": pd.Categorical(condition, ["WT", "cKO"])}, index=samples)
    inference = DefaultInference(n_cpus=4)
    dds = DeseqDataSet(counts=pd.DataFrame(counts.T.astype(int), index=samples, columns=sites.astype(str)), metadata=meta,
                       design="~condition", refit_cooks=False, quiet=True, inference=inference)
    dds.fit_size_factors()
    dds.obs["size_factors"] = factors
    dds.fit_genewise_dispersions()
    dds.fit_dispersion_trend()
    dds.fit_dispersion_prior()
    dds.fit_MAP_dispersions()
    dds.fit_LFC()
    test = DeseqStats(dds, contrast=["condition", "cKO", "WT"], cooks_filter=False, independent_filter=False, quiet=True, inference=inference)
    test.summary()
    test.lfc_shrink(coeff="condition[T.cKO]")
    deseq2 = test.results_df
    result = pd.DataFrame({"site": sites, "chrom": np.asarray(place["Chr"], str), "start": np.asarray(place["Start"], int), "end": np.asarray(place["End"], int)})
    for name, chosen in {"conc": second | ~second, "conc_cko": second, "conc_wt": ~second}.items():
        result[name] = np.log2(np.maximum(scaled[:, chosen].mean(axis=1), 1))
    result["fold"] = deseq2["log2FoldChange"].fillna(0).to_numpy()
    result["pvalue"] = deseq2["pvalue"].fillna(1).to_numpy()
    result["padj"] = stats.false_discovery_control(result["pvalue"])
    fold, pvalue = quasi_likelihood(counts, second, reads)
    edger = pd.DataFrame({"site": sites, "fold": fold, "pvalue": pvalue, "padj": stats.false_discovery_control(pvalue)})

    # Compare the two tests.
    rows = []
    for cutoff in [0.01, 0.05, 0.1]:
        e, d = edger["padj"] <= cutoff, result["padj"] <= cutoff
        rows.append({"cutoff": cutoff, "edger": e.sum(), "deseq2": d.sum(), "both": (e & d).sum()})
        print(f"FDR {cutoff}: quasi-likelihood {e.sum()}, PyDESeq2 {d.sum()}, both {(e & d).sum()}")
    changed = pd.DataFrame(rows)
    fig, ax = plt.subplots(figsize=(6, 5))
    n = changed.loc[1]
    venn2((int(n.edger - n.both), int(n.deseq2 - n.both), int(n.both)),
          set_labels=("Quasi-likelihood", "PyDESeq2"), set_colors=("red", "green"), alpha=0.3, ax=ax,
          layout_algorithm=DefaultLayoutAlgorithm(fixed_subset_sizes=(1, 1, 1)))
    ax.set_title("Binding Site Overlaps")
    fig.savefig("venn.svg")
    plt.close(fig)

    # Draw the samples again, by the changed sites only.
    sure = result["padj"].to_numpy() <= 0.05
    fewer, share = pca(logs[sure], samples)
    print(f"changed sites: PC1 {share[0]:.1f}%, PC2 {share[1]:.1f}%")
    draw_pca(fewer, share, "pca_changed.svg")

    # Draw the change against the strength.
    fig, ax = plt.subplots(figsize=(7, 6), layout="constrained")
    ax.hexbin(result["conc"], result["fold"], gridsize=150, bins="log", cmap="Blues", mincnt=1)
    ax.scatter(result["conc"][sure], result["fold"][sure], color=COLOURS["cKO"], s=4)
    ax.axhline(0, color="dodgerblue", lw=1)
    ax.plot(*lowess(result["fold"], result["conc"], delta=0.01 * np.ptp(result["conc"])).T, color="red", lw=1)
    ax.set(xlabel="log concentration", ylabel="log Fold Change: cKO - WT", title=f"cKO vs. WT ({sure.sum()} FDR < 0.050)", ylim=(-8, 8))
    fig.savefig("ma.png", dpi=150)
    plt.close(fig)

    # Draw the change against the evidence.
    fig, ax = plt.subplots(figsize=(7, 6), layout="constrained")
    for mine, label, colour in [(~sure, "FDR >0.05", COLOURS["WT"]), (sure, "FDR<=0.05", COLOURS["cKO"])]:
        ax.scatter(result["fold"][mine], -np.log10(result["padj"][mine]), color=colour, s=6, label=label)
    ax.set(xlabel="log2 Fold Change", ylabel="-log10(FDR)", title=f"Contrast: cKO vs. WT [{sure.sum()} FDR<=0.050]")
    ax.legend()
    fig.savefig("volcano.png", dpi=150)
    plt.close(fig)

    # Draw the most variable sites as a heatmap.
    variable = np.sort(np.argsort(-logs.var(axis=1, ddof=1), kind="stable")[:1000])
    print(f"{len(variable)} sites in the heatmap, {sure[variable].sum()} of them changed")
    shown = stats.zscore(logs[variable], axis=1, ddof=1)
    down, across = tree(logs[variable]), tree(logs[variable].T)
    order = cluster.hierarchy.leaves_list(across)
    fig, axes = plt.subplots(2, 2, figsize=(7, 7), width_ratios=[1, 4], height_ratios=[1, 5], layout="constrained")
    plain = {"no_labels": True, "color_threshold": 0, "above_threshold_color": "black"}
    with plt.rc_context({"lines.linewidth": 0.4}):
        cluster.hierarchy.dendrogram(down, ax=axes[1, 0], orientation="left", **plain)
    cluster.hierarchy.dendrogram(across, ax=axes[0, 1], **plain)
    for ax in (axes[0, 0], axes[0, 1], axes[1, 0]):
        ax.axis("off")
    ax, scheme = axes[1, 1], LinearSegmentedColormap.from_list("", ["red", "black", "lime"], 13)
    image = ax.imshow(shown[np.ix_(cluster.hierarchy.leaves_list(down), order)], cmap=scheme, aspect="auto", origin="lower", interpolation="nearest", vmin=-2.05, vmax=2.05)
    ax.set_xticks(range(6), [samples[i] for i in order], rotation=90)
    ax.set_yticks([])
    fig.colorbar(image, ax=axes[0, 0], label="Row Z-Score", location="bottom", fraction=0.4)
    fig.savefig("heatmap.svg")
    plt.close(fig)

    # Save the results.
    up, less = result[sure & (result["fold"] > 0)], result[sure & (result["fold"] < 0)]
    print(f"stronger in cKO {len(up)}, stronger in WT {len(less)}")
    for table, file in [(up, "cKO_enriched.bed"), (less, "WT_enriched.bed")]:
        table.assign(start=table["start"] - 1)[["chrom", "start", "end"]].to_csv(file, sep="\t", header=False, index=False)
    info.to_csv("samples.csv", index=False)
    points.to_csv("pca.csv", index_label="sample")
    fewer.to_csv("pca_changed.csv", index_label="sample")
    pd.DataFrame(alike, index=samples, columns=samples).to_csv("correlation.csv", index_label="sample")
    changed.to_csv("changed.csv", index=False)
    result.to_csv("deseq2.csv", index=False)
    edger.to_csv("edger.csv", index=False)
    pd.DataFrame(shown, index=sites[variable], columns=samples).to_csv("heatmap.csv", index_label="site")
