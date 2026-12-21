"""The course's episode "Extra exploration of design matrices" in Python, with no BioLang: designs
from formulaic (the formula library PyDESeq2 uses), named as R names them, ExploreModelMatrix's
pictures drawn with matplotlib, and the tests with PyDESeq2.

Run from the lesson's folder, with data/ beside it. Writes the three tables the other programs
write and the figures under the names the course's R gives them.
"""
import re

import matplotlib

matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from formulaic import model_matrix
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

COLOURS = plt.get_cmap("tab10").colors


def r_names(columns):
    """formulaic's column names as R's model.matrix() gives them."""
    def one(c):
        if c == "Intercept":
            return "(Intercept)"
        return ":".join(re.sub(r"^C\((\w+)\)", r"\1", re.sub(r"\[(?:T\.)?(.*)\]$", r"\1", p)) for p in c.split(":"))
    return [one(c) for c in columns]


def design_of(data, formula):
    d = model_matrix(formula, data)
    d.columns = r_names(d.columns)
    return pd.DataFrame(np.asarray(d, dtype=float), columns=d.columns)


def cell_texts(d, i):
    return [c for c in d.columns if d[c].iloc[i] != 0]


fitted_rows = []


def fitted_of(name, data, d, vars_, x, y, split=None, files=None):
    """Keep each group's fitted value and draw ExploreModelMatrix's picture: the groups as
    cells of x against y (one picture per level of split), each cell listing its coefficients."""
    data = data.reset_index(drop=True)
    keys = sorted(vars_)
    combo = [", ".join(f"{v}={data[v].iloc[i]}" for v in keys) for i in range(len(data))]
    first = {}
    for i, k in enumerate(combo):
        first.setdefault(k, i)
    for k in sorted(first):
        fitted_rows.append({"key": f"{name}: {k}", "fitted": " + ".join(cell_texts(d, first[k])),
                            "samples": combo.count(k)})
    levels = [None] if split is None else sorted(data[split].unique(), key=str)
    for n, level in enumerate(levels, 1):
        part = data if level is None else data[data[split] == level]
        xs = sorted(part[x].unique(), key=lambda v: (isinstance(v, str), v))
        ys = sorted(part[y].unique(), key=lambda v: (isinstance(v, str), v))
        fig, ax = plt.subplots(figsize=(7, 7))
        colour_of = {c: COLOURS[k % len(COLOURS)] for k, c in enumerate(d.columns)}
        for i in part.index:
            if i != first[combo[i]]:
                continue
            terms = cell_texts(d, i)
            for t, term in enumerate(terms):
                label = term + (" +" if t < len(terms) - 1 else "")
                ax.text(xs.index(part[x][i]), ys.index(part[y][i]) + (len(terms) - 1) / 2 * 0.06 - t * 0.06, label,
                        ha="center", va="center", color=colour_of[term], fontsize=11)
        ax.set_xticks(range(len(xs)), [str(v) for v in xs])
        ax.set_yticks(range(len(ys)), [str(v) for v in ys])
        for k in range(len(xs) - 1):
            ax.axvline(k + 0.5, color="black", linewidth=0.8)
        for k in range(len(ys) - 1):
            ax.axhline(k + 0.5, color="black", linewidth=0.8)
        ax.set_xlim(-0.5, len(xs) - 0.5)
        ax.set_ylim(-0.5, len(ys) - 0.5)
        ax.set_xlabel(x)
        ax.set_ylabel(y)
        if level is not None:
            ax.set_title(f"{split} = {level}", loc="left", fontsize=11)
        fig.savefig(f"design_{files or name}_{n}.svg")
        plt.close(fig)


# Read the sample table.
meta = pd.read_csv("data/GSE96870_coldata_all.csv")
print(meta.head())
print(pd.crosstab(meta["time"], meta["infection"]))
print(meta["age"].value_counts())
cooccurrence = (meta.groupby(["sex", "time", "tissue"]).size().reset_index(name="samples"))
cooccurrence = pd.DataFrame({"combination": "sex=" + cooccurrence["sex"] + ", time=" + cooccurrence["time"]
                             + ", tissue=" + cooccurrence["tissue"], "samples": cooccurrence["samples"]})
for n, tissue in enumerate(sorted(meta["tissue"].unique()), 1):
    part = meta[meta["tissue"] == tissue].groupby(["time", "sex"]).size().unstack(fill_value=0)
    fig, ax = plt.subplots(figsize=(7, 7))
    image = ax.imshow(part.values, cmap=matplotlib.colors.LinearSegmentedColormap.from_list("n", ["white", "#009ACD"]),
                      vmin=0, vmax=int(meta.groupby(["sex", "time", "tissue"]).size().max()), origin="lower", aspect="auto")
    for (r, c), v in np.ndenumerate(part.values):
        ax.text(c, r, str(v), ha="center", va="center")
    ax.set_xticks(range(part.shape[1]), part.columns)
    ax.set_yticks(range(part.shape[0]), part.index)
    ax.set_xlabel("sex")
    ax.set_ylabel("time")
    ax.set_title(f"tissue = {tissue}", loc="left", fontsize=11)
    fig.colorbar(image, ax=ax, shrink=0.3, label="Number of\nobservations")
    fig.savefig(f"cooccurrence_{n}.svg")
    plt.close(fig)

# Compare males and females.
meta_noninf_spc = meta[(meta["time"] == "Day0") & (meta["tissue"] == "Spinalcord")]
fitted_of("sex", meta_noninf_spc, design_of(meta_noninf_spc, "~ sex"), ["sex"], "sex", "sex")
# Leave out the intercept.
fitted_of("sex_noint", meta_noninf_spc, design_of(meta_noninf_spc, "~ 0 + sex"), ["sex"], "sex", "sex")
# Compare the days.
meta_male_spc = meta[(meta["sex"] == "Male") & (meta["tissue"] == "Spinalcord")]
fitted_of("time", meta_male_spc, design_of(meta_male_spc, "~ time"), ["time"], "time", "time")
# Two factors.
meta_noninf = meta[meta["time"] == "Day0"]
fitted_of("sex_tissue", meta_noninf, design_of(meta_noninf, "~ sex + tissue"), ["sex", "tissue"], "tissue", "sex")
# Two factors and their interaction.
fitted_of("sex_tissue_int", meta_noninf, design_of(meta_noninf, "~ sex * tissue"), ["sex", "tissue"], "tissue", "sex")
# One factor of the combinations.
meta_combined = meta_noninf.assign(sex_tissue=meta_noninf["sex"] + "_" + meta_noninf["tissue"])
fitted_of("sex_tissue_combined", meta_combined, design_of(meta_combined, "~ 0 + sex_tissue"), ["sex_tissue"],
          "sex_tissue", "sex_tissue")
# Paired samples.
meta_fem_day0 = meta[(meta["sex"] == "Female") & (meta["time"] == "Day0")]
fitted_of("paired", meta_fem_day0, design_of(meta_fem_day0, "~ C(mouse) + tissue"), ["mouse", "tissue"], "mouse", "tissue")
# Compare within and between mice.
meta_fem_day04 = meta[(meta["sex"] == "Female") & meta["time"].isin(["Day0", "Day4"])].reset_index(drop=True)
within = design_of(meta_fem_day04, "~ C(mouse)")
spinal = meta_fem_day04["tissue"] == "Spinalcord"
within["Spc.Day0"] = (spinal & (meta_fem_day04["time"] == "Day0")).astype(float)
within["Spc.Day4"] = (spinal & (meta_fem_day04["time"] == "Day4")).astype(float)
print(within)
fitted_of("within_between", meta_fem_day04, within, ["mouse", "time", "tissue"], "mouse", "tissue", split="time")

# Read the counts.
counts = pd.read_csv("data/GSE96870_counts_cerebellum.csv", index_col=0)
coldata = pd.read_csv("data/GSE96870_coldata_cerebellum.csv", index_col=0)
counts = counts.loc[counts.sum(axis=1) > 5, coldata.index]
coldata["sex_time"] = coldata["sex"] + "_" + coldata["time"]
work = DefaultInference(n_cpus=1)


def deseq_names(names, refs):
    """DESeq2's resultsNames for R's coefficient names."""
    def one(c):
        if c == "(Intercept)":
            return "Intercept"
        if ":" in c:
            return c.replace(":", ".")
        factor = next((v for v in refs if c.startswith(v)), None)
        return f"{factor}_{c[len(factor):]}_vs_{refs[factor]}" if factor else c
    return [one(c) for c in names]


def fit(formula):
    dds = DeseqDataSet(counts=counts.T, metadata=coldata, design=formula, inference=work, quiet=True)
    dds.deseq2()
    names = r_names(dds.obsm["design_matrix"].columns)
    print(names)
    return dds, names


def test(dds, names, weights):
    """A Wald test of one contrast, given as a weight for each coefficient, by name."""
    vector = np.array([float(weights.get(n, 0)) for n in names])
    stats = DeseqStats(dds, contrast=vector, alpha=0.1, inference=work, quiet=True)
    stats.summary()
    return stats.results_df


def show(name, res):
    found = res["padj"] < 0.1
    up = int((found & (res["log2FoldChange"] > 0)).sum())
    down = int((found & (res["log2FoldChange"] < 0)).sum())
    outliers = int(((res["baseMean"] > 0) & res["pvalue"].isna()).sum())
    low = int((res["pvalue"].notna() & res["padj"].isna()).sum())
    print(f"{name}: up {up} down {down} outliers {outliers} low counts {low}")
    return {"up": up, "down": down}


refs = {"sex": "Female", "time": "Day0"}


def scatter(a, b, file):
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(a, b, s=12, facecolors="none", edgecolors="black", linewidths=0.6)
    lo, hi = np.nanmin([np.nanmin(a), np.nanmin(b)]), np.nanmax([np.nanmax(a), np.nanmax(b)])
    ax.plot([lo, hi], [lo, hi], color="black", linewidth=0.8)
    fig.savefig(file)
    plt.close(fig)


# Fit sex and day.
dds, names = fit("~ sex + time")
fitted_of("fit_sex_time", coldata, pd.DataFrame(np.asarray(dds.obsm["design_matrix"], dtype=float),
          columns=deseq_names(names, refs)), ["sex", "time"], "time", "sex", files="fit_sex_time")
res_time = test(dds, names, {"timeDay8": 1})
res_time_num = test(dds, names, dict(zip(names, [0, 0, 0, 1])))
scatter(res_time["log2FoldChange"], res_time_num["log2FoldChange"], "compare_lfc.png")
scatter(-np.log10(res_time["pvalue"]), -np.log10(res_time_num["pvalue"]), "compare_p.png")
# Fit sex, day and their interaction.
dds_int, names_int = fit("~ sex * time")
fitted_of("fit_sex_time_int", coldata, pd.DataFrame(np.asarray(dds_int.obsm["design_matrix"], dtype=float),
          columns=deseq_names(names_int, refs)), ["sex", "time"], "time", "sex", files="fit_sex_time_int")
res_time_female = test(dds_int, names_int, {"timeDay8": 1})
res_time_int = test(dds_int, names_int, {"sexMale:timeDay8": 1})
# Fit one factor of sex and day.
dds_single, names_single = fit("~ 0 + sex_time")
fitted_of("fit_sex_time_single", coldata, pd.DataFrame(np.asarray(dds_single.obsm["design_matrix"], dtype=float),
          columns=names_single), ["sex", "time"], "time", "sex", files="fit_sex_time_single")
res_time_female_single = test(dds_single, names_single, {"sex_timeFemale_Day8": 1, "sex_timeFemale_Day0": -1})
res_time_int_single = test(dds_single, names_single, dict(zip(names_single, [1, 0, -1, -1, 0, 1])))
# Compare the answers.
scatter(-np.log10(res_time_female["pvalue"]), -np.log10(res_time_female_single["pvalue"]), "compare_female.png")
scatter(-np.log10(res_time_int["pvalue"]), -np.log10(res_time_int_single["pvalue"]), "compare_interaction.png")

# Save the results.
rows = []
for name, res in [("day8_vs_day0", res_time), ("day8_vs_day0_weights", res_time_num),
                  ("female_day8_vs_day0", res_time_female), ("female_day8_vs_day0_single", res_time_female_single),
                  ("interaction_day8", res_time_int), ("interaction_day8_single", res_time_int_single)]:
    rows.append({"test": name, **show(name, res)})
pd.DataFrame(rows).to_csv("tests.csv", index=False)
pd.DataFrame(fitted_rows).to_csv("fitted.csv", index=False)
cooccurrence.to_csv("cooccurrence.csv", index=False)
