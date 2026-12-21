"""Extra exploration of design matrices: how a formula such as ~ sex * tissue becomes the
columns of a design, what each group's fitted value is made of, and how the same question is
asked of differently built designs, with the samples of GSE96870 (Blackmore and others, 2017):
cerebellum and spinal cord of female and male mice, before and 4 and 8 days after infection.
"""
import biolang as bl
import pandas as pd

# Read the sample table.
# BioLang reads the file and builds the designs; pandas holds the tables.
meta = bl.read_csv("data/GSE96870_coldata_all.csv").to_pandas()
print(f"samples {len(meta)}")


def tally(t, a, b):
    for key, n in sorted((t[a].astype(str) + " " + t[b].astype(str)).value_counts().items()):
        print(f"  {key}: {n}")


tally(meta, "time", "infection")
tally(meta, "age", "organism")
combination = "sex=" + meta["sex"] + ", time=" + meta["time"] + ", tissue=" + meta["tissue"]
cooccurrence = combination.value_counts().sort_index().rename_axis("combination").reset_index(name="samples")
for r in cooccurrence.itertuples():
    print(f"  {r.combination}: {r.samples}")


# What each group's fitted value is made of: the coefficients its rows of the design use, as
# ExploreModelMatrix writes them. The design is a table: the sample, then a column per coefficient.
# The variables of a group are named in alphabetical order.
def fitted_of(name, data, d, vars_):
    coefs = [c for c in d.columns if c != "name"]
    keys = sorted(vars_)
    rows = []
    for i in range(len(data)):
        parts = [c for c in coefs if d[c].iloc[i] != 0]
        odd = [c for c in parts if d[c].iloc[i] != 1]
        if odd:
            raise ValueError(f"{name}: weight other than 1 in {odd}")
        rows.append({"combination": ", ".join(f"{v}={data[v].iloc[i]}" for v in keys), "fitted": " + ".join(parts)})
    rows = pd.DataFrame(rows)
    out = pd.DataFrame([{"key": f"{name}: {k}", "fitted": g["fitted"].iloc[0], "samples": len(g)}
                        for k, g in sorted(rows.groupby("combination"), key=lambda kv: kv[0])])
    print(f"{name}: {' '.join(coefs)}")
    for r in out.itertuples():
        print(f"  {r.key}: {r.fitted} ({r.samples})")
    return out


def design_of(data, formula):
    return bl.to_table(bl.model_matrix(data, formula, {"rows": "sample"})).to_pandas()


def as_category(d, column):
    """A number used as a category, written factor(mouse), is named as R names a factor column."""
    return d.rename(columns=lambda c: c.replace(f"factor({column})", column))


# Compare males and females.
# Uninfected spinal cord: an intercept for the females, and the difference of the males.
meta_noninf_spc = meta[(meta["time"] == "Day0") & (meta["tissue"] == "Spinalcord")].reset_index(drop=True)
print(f"uninfected spinal cord {len(meta_noninf_spc)}")
f1 = fitted_of("sex", meta_noninf_spc, design_of(meta_noninf_spc, "~ sex"), ["sex"])

# Leave out the intercept.
# Then each sex has a coefficient of its own.
f2 = fitted_of("sex_noint", meta_noninf_spc, design_of(meta_noninf_spc, "~ 0 + sex"), ["sex"])

# Compare the days.
# Male spinal cord: day 0 is the intercept; day 4 and day 8 are differences from it.
meta_male_spc = meta[(meta["sex"] == "Male") & (meta["tissue"] == "Spinalcord")].reset_index(drop=True)
print(f"male spinal cord {len(meta_male_spc)}")
f3 = fitted_of("time", meta_male_spc, design_of(meta_male_spc, "~ time"), ["time"])

# Two factors.
# Uninfected samples of both tissues: each factor adds its own difference.
meta_noninf = meta[meta["time"] == "Day0"].reset_index(drop=True)
print(f"uninfected {len(meta_noninf)}")
f4 = fitted_of("sex_tissue", meta_noninf, design_of(meta_noninf, "~ sex + tissue"), ["sex", "tissue"])

# Two factors and their interaction.
# The male spinal cord gets one more coefficient: how much the tissue difference differs in males.
f5 = fitted_of("sex_tissue_int", meta_noninf, design_of(meta_noninf, "~ sex * tissue"), ["sex", "tissue"])

# One factor of the combinations.
# The same four groups, each with its own coefficient.
meta_combined = meta_noninf.assign(sex_tissue=meta_noninf["sex"] + "_" + meta_noninf["tissue"])
f6 = fitted_of("sex_tissue_combined", meta_combined, design_of(meta_combined, "~ 0 + sex_tissue"), ["sex_tissue"])

# Paired samples.
# Uninfected females, both tissues of each mouse: a coefficient per mouse, and the tissue
# difference within the mice.
meta_fem_day0 = meta[(meta["sex"] == "Female") & (meta["time"] == "Day0")].reset_index(drop=True)
print(f"uninfected females {len(meta_fem_day0)}")
f7 = fitted_of("paired", meta_fem_day0, as_category(design_of(meta_fem_day0, "~ factor(mouse) + tissue"), "mouse"),
               ["mouse", "tissue"])

# Compare within and between mice.
# Females at day 0 and day 4: a coefficient per mouse, and the spinal cord's difference from
# the cerebellum at each day, built by hand as two more columns.
meta_fem_day04 = meta[(meta["sex"] == "Female") & meta["time"].isin(["Day0", "Day4"])].reset_index(drop=True)
print(f"females at day 0 and 4 {len(meta_fem_day04)}")
spinal = meta_fem_day04["tissue"] == "Spinalcord"
within = as_category(design_of(meta_fem_day04, "~ factor(mouse)"), "mouse").assign(
    **{"Spc.Day0": (spinal & (meta_fem_day04["time"] == "Day0")).astype(int),
       "Spc.Day4": (spinal & (meta_fem_day04["time"] == "Day4")).astype(int)})
f8 = fitted_of("within_between", meta_fem_day04, within, ["mouse", "time", "tissue"])

# Read the counts.
# The cerebellum samples, ordered and filtered as in the earlier lessons.
counts_all = bl.read_csv("data/GSE96870_counts_cerebellum.csv").to_pandas()
coldata = bl.read_csv("data/GSE96870_coldata_cerebellum.csv").to_pandas()
coldata["sex_time"] = coldata["sex"] + "_" + coldata["time"]
names = list(coldata["sample"])
counts = counts_all.loc[counts_all[names].sum(axis=1) > 5, ["gene"] + names].reset_index(drop=True)
print(f"genes {len(counts)} samples {len(names)}")


# DESeq2 names the coefficients of a fit its own way (resultsNames): Intercept, a level as
# sex_Male_vs_Female, an interaction as sexMale.timeDay8.
def deseq_names(d, refs):
    def named(c):
        factor = next((v for v in refs if c.startswith(v) and ":" not in c), None)
        if c == "(Intercept)":
            return "Intercept"
        if ":" in c:
            return c.replace(":", ".")
        return f"{factor}_{c[len(factor):]}_vs_{refs[factor]}" if factor else c
    return d.rename(columns=named)


refs = {"sex": "Female", "time": "Day0"}


def show(name, r):
    s = r["summary"]
    print(f"{name}: up {s['up']} down {s['down']} outliers {s['outliers']} low counts {s['low_mean']}")


# Fit sex and day.
# Day 8 against day 0 asked twice: by naming the levels, and by the weights of the coefficients.
d9 = bl.model_matrix(coldata, "~ sex + time", {"rows": "sample"})
f9 = fitted_of("fit_sex_time", coldata, deseq_names(bl.to_table(d9).to_pandas(), refs), ["sex", "time"])
fit = bl.nb_fit(counts, d9)
res_time = bl.nb_test(fit, {"factor": "time", "level": "Day8", "versus": "Day0"})
res_time_num = bl.nb_test(fit, [0, 0, 0, 1])
show("day 8 against day 0", res_time)
show("day 8 against day 0, by weights", res_time_num)

# Fit sex, day and their interaction.
# Day 8 against day 0 is now the change in the females; the interaction how much more or less
# it is in the males.
d10 = bl.model_matrix(coldata, "~ sex * time", {"rows": "sample"})
f10 = fitted_of("fit_sex_time_int", coldata, deseq_names(bl.to_table(d10).to_pandas(), refs), ["sex", "time"])
fit_int = bl.nb_fit(counts, d10)
res_time_female = bl.nb_test(fit_int, {"factor": "time", "level": "Day8", "versus": "Day0"})
res_time_int = bl.nb_test(fit_int, "sexMale:timeDay8")

# Fit one factor of sex and day.
# Six groups, each with its own coefficient; the same two questions asked as differences of them.
d11 = bl.model_matrix(coldata, "~ 0 + sex_time", {"rows": "sample"})
f11 = fitted_of("fit_sex_time_single", coldata, bl.to_table(d11).to_pandas(), ["sex", "time"])
print(f"coefficients {' '.join(bl.colnames(d11))}")
fit_single = bl.nb_fit(counts, d11)
res_time_female_single = bl.nb_test(fit_single, {"factor": "sex_time", "level": "Female_Day8", "versus": "Female_Day0"})
res_time_int_single = bl.nb_test(fit_single, [1, 0, -1, -1, 0, 1])
show("females, day 8 against day 0", res_time_female)
show("females, day 8 against day 0, one factor", res_time_female_single)
show("interaction", res_time_int)
show("interaction, one factor", res_time_int_single)

# Compare the answers.
# The same question asked of two designs gives the same p-values.
a = res_time["results"].to_pandas()
b = res_time_num["results"].to_pandas()
print(f"largest difference of log2fc, by name and by weights: {(a['log2fc'] - b['log2fc']).abs().max():.2e}")
print(f"largest difference of p, by name and by weights: {(a['pvalue'] - b['pvalue']).abs().max():.2e}")


# Save the results.
def tested(name, r):
    t = r["results"].to_pandas()
    found = t[t["padj"].notna() & (t["padj"] < 0.1)]
    return {"test": name, "up": int((found["log2fc"] > 0).sum()), "down": int((found["log2fc"] < 0).sum())}


pd.DataFrame([tested("day8_vs_day0", res_time), tested("day8_vs_day0_weights", res_time_num),
              tested("female_day8_vs_day0", res_time_female), tested("female_day8_vs_day0_single", res_time_female_single),
              tested("interaction_day8", res_time_int), tested("interaction_day8_single", res_time_int_single)]).to_csv("tests.csv", index=False)
pd.concat([f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11]).to_csv("fitted.csv", index=False)
cooccurrence.to_csv("cooccurrence.csv", index=False)
print("saved tests.csv, fitted.csv and cooccurrence.csv")
