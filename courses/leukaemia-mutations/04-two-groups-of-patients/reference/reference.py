"""The lesson in pandas, scipy and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, fisher_exact
from scipy.stats.contingency import odds_ratio

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)

CHANGING = ["Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site", "Translation_Start_Site"]

# How many patients are in each group?
first = pd.read_csv("data/APL_primary.maf.gz", sep="\t")
second = pd.read_csv("data/APL_relapse.maf.gz", sep="\t")
size_1, size_2 = first["Tumor_Sample_Barcode"].nunique(), second["Tumor_Sample_Barcode"].nunique()
print(size_1, "patients at first,", size_2, "after a relapse")


# Which genes differ between the two groups?
def dodged(rows, x, file, colors, tilt=0):
    """Two bars beside each other for each row."""
    fig, ax = figure(6.2, 3.5)
    for i, (name, color) in enumerate(colors.items()):
        ax.bar(np.arange(len(rows)) + 0.4 * i - 0.2, rows[name], width=0.4, color=color, label=name)
    ax.set_xticks(range(len(rows)), rows[x], rotation=tilt)
    ax.set(ylabel="percent of patients")
    ax.legend()
    save(fig, file)


count = lambda rows: rows[rows["Variant_Classification"].isin(CHANGING)].groupby("Hugo_Symbol")["Tumor_Sample_Barcode"].nunique()
both = pd.DataFrame({"primary": count(first), "relapse": count(second)}).fillna(0).astype(int)
both = both[(both >= 5).any(axis=1)]
out = []
for gene, r in both.iterrows():
    table = [[r["primary"], size_1 - r["primary"]], [r["relapse"], size_2 - r["relapse"]]]
    ratio = odds_ratio(table)
    low, high = ratio.confidence_interval(0.95)
    out.append({"gene": gene, "primary": r["primary"], "relapse": r["relapse"], "odds_ratio": ratio.statistic, "lower": low, "upper": high, "p": fisher_exact(table).pvalue})
compared = pd.DataFrame(out).sort_values("p")
compared["p_adjusted"] = false_discovery_control(compared["p"])
print(compared)
compared.to_csv("relapse.csv", index=False)
fig, ax = figure(6, 3.4)
some = compared[compared["odds_ratio"] > 0]
ax.errorbar(some["odds_ratio"], some["gene"], xerr=[some["odds_ratio"] - some["lower"], some["upper"] - some["odds_ratio"]], fmt="o", color="black")
ax.axvline(1, color="black", linestyle="--")
ax.set(xscale="log", xlabel="odds ratio")
ax.invert_yaxis()
save(fig, "relapse.svg")
dodged(pd.DataFrame({"gene": compared["gene"], "primary": 100 * compared["primary"] / size_1, "relapse": 100 * compared["relapse"] / size_2}), "gene", "shares.svg", {"primary": COLORS[0], "relapse": COLORS[1]})

# Does a type of leukaemia have its own mutations?
everything = pd.read_csv("data/tcga_laml.maf.gz", sep="\t")
maf = everything[everything["Variant_Classification"].isin(CHANGING)]
patients = everything["Tumor_Sample_Barcode"].unique()
type_of = pd.read_csv("data/tcga_laml_annot.tsv", sep="\t").set_index("Tumor_Sample_Barcode")["FAB_classification"].reindex(patients)
size = type_of.value_counts()
who = maf.groupby("Hugo_Symbol")["Tumor_Sample_Barcode"].agg(lambda s: list(s.unique()))
out = []
for gene, group in who[who.str.len() > 5].items():
    for t in sorted(size.index):
        inside = int((type_of[group] == t).sum())
        outside = len(group) - inside
        table = [[inside, size[t] - inside], [outside, len(patients) - size[t] - outside]]
        out.append({"what": f"{gene} {t}", "inside": inside, "outside": outside, "odds_ratio": odds_ratio(table).statistic, "p": fisher_exact(table).pvalue, "in this type": 100 * inside / size[t], "in all others": 100 * outside / (len(patients) - size[t])})
tests = pd.DataFrame(out).sort_values("p")
tests["p_adjusted"] = false_discovery_control(np.minimum(1, tests["p"]))
found = tests[tests["p"] < 0.05]
print(len(tests), "tests")
print(found)
found[["what", "inside", "outside", "odds_ratio", "p", "p_adjusted"]].to_csv("types.csv", index=False)
dodged(found, "what", "types.svg", {"in all others": "#b8b8b8", "in this type": COLORS[0]}, 45)

# Why do the odds ratios differ a little?
print(odds_ratio([[1, 123], [11, 47]]).statistic)

# Are these the numbers of the maftools guide?
# The course's own code gave the printed numbers; the BioLang program compares with them.
