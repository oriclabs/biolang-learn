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


# Are two genes changed together by chance?
CHANGING = ["Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site", "Translation_Start_Site"]
everything = pd.read_csv("data/tcga_laml.maf.gz", sep="\t")
maf = everything[everything["Variant_Classification"].isin(CHANGING)]
patients = everything["Tumor_Sample_Barcode"].unique()
by_gene = maf.groupby("Hugo_Symbol")["Tumor_Sample_Barcode"].agg(variants="size", patients="nunique").reset_index(names="gene")
genes = by_gene.sort_values(["patients", "variants"], ascending=False, kind="stable")
top = list(genes["gene"].head(25))
who = {g: set(maf.loc[maf["Hugo_Symbol"] == g, "Tumor_Sample_Barcode"]) for g in top}


def test_pair(a, b):
    both = len(who[a] & who[b])
    only_a, only_b = len(who[a]) - both, len(who[b]) - both
    neither = len(patients) - both - only_a - only_b
    table = [[both, only_a], [only_b, neither]]
    return {"pair": " + ".join(sorted([a, b])), "both": both, "one": only_a + only_b, "neither": neither, "odds_ratio": odds_ratio(table).statistic, "p": fisher_exact(table).pvalue}


print(test_pair("ASXL1", "RUNX1"))

# What about all pairs of 25 genes?
indices = [(j, i) for i in range(25) for j in range(i)]
every = pd.DataFrame([test_pair(top[j], top[i]) for j, i in indices])
every["p_adjusted"] = false_discovery_control(np.minimum(1, every["p"]))
every["tends"] = np.where(every["odds_ratio"] > 1, "together", "apart")
below = every[every["p"] < 0.05].sort_values("p")
print(below)
below.to_csv("pairs.csv", index=False)
grid = np.full((25, 25), np.nan)
for (j, i), p, o in zip(indices, every["p"], every["odds_ratio"]):
    grid[i, j] = (1 if o > 1 else -1) * min(4, -np.log10(p))
fig, ax = figure(6.2, 5.2)
picture = ax.pcolormesh(range(25), range(25), grid, cmap="RdBu_r", vmin=-4, vmax=4)
ax.set(xticks=range(25), yticks=range(25))
ax.set_xticklabels(top, rotation=90, fontsize=8)
ax.set_yticklabels(top, fontsize=8)
ax.invert_yaxis()
fig.colorbar(picture, label="-log10 p")
save(fig, "pairs.svg")

# Do the changes hit the same place of the protein?
place = maf["Protein_Change"].astype(str).str.extract(r"([0-9]+)")[0]
spots = (maf["Hugo_Symbol"] + " " + place).dropna().value_counts().rename("variants").rename_axis("spot").reset_index()
hot = spots[spots["variants"] >= 5].sort_values(["variants", "spot"], ascending=[False, True])
print(hot)
hot.to_csv("spots.csv", index=False)
own = spots[spots["spot"].str.startswith("DNMT3A ")]
at = own["spot"].str.split().str[1].astype(int)
fig, ax = figure(6.4, 3)
ax.stem(at, own["variants"], basefmt=" ")
ax.set(xlim=(0, 912), xlabel="place in DNMT3A", ylabel="variants")
save(fig, "dnmt3a.svg")

# Why do the odds ratios differ a little?
print(odds_ratio([[4, 1], [12, 176]]).statistic)

# Are these the numbers of the maftools guide?
# The course's own code gave the printed numbers; the BioLang program compares with them.
