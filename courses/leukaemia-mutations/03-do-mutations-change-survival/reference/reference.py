"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from itertools import combinations
from scipy.stats import false_discovery_control
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import survdiff

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def steps_of(rows, group="group", time="time", event="event"):
    """The Kaplan-Meier curve of each group, a row for each time, with the range that R draws."""
    out = []
    for name, own in rows.groupby(group):
        k = own.groupby(time)[event].agg(events="sum", count="size").reset_index().rename(columns={time: "time"})
        k["at_risk"] = len(own) - k["count"].cumsum() + k["count"]
        k["censored"] = k["count"] - k["events"]
        k["survival"] = (1 - k["events"] / k["at_risk"]).cumprod()
        with np.errstate(divide="ignore", invalid="ignore"):
            error = np.sqrt((k["events"] / (k["at_risk"] * (k["at_risk"] - k["events"]))).cumsum())
            k["std_error"] = k["survival"] * error
            k["lower"] = k["survival"] * np.exp(-1.959963984540054 * error)
            k["upper"] = np.minimum(1, k["survival"] * np.exp(1.959963984540054 * error))
        k.insert(0, "group", name)
        out.append(k)
    return pd.concat(out)[["group", "time", "at_risk", "events", "censored", "survival", "std_error", "lower", "upper"]]


def half(times, values):
    """When a curve reaches one half; midway between two steps when it rests exactly there."""
    under = np.flatnonzero(values <= 0.5 + 1e-9)
    if len(under) == 0:
        return np.nan
    i = under[0]
    after = np.flatnonzero(values < 0.5 - 1e-9)
    return (times[i] + times[after[0]]) / 2 if values[i] > 0.5 - 1e-9 and len(after) else times[i]


def medians(rows, **columns):
    k = steps_of(rows, **columns)
    return pd.DataFrame([{"group": g, "n": int(o["at_risk"].iloc[0]), "events": o["events"].sum(), **{to: half(o["time"].values, o[of].values) for to, of in (("median", "survival"), ("lower", "lower"), ("upper", "upper"))}} for g, o in k.groupby("group")])


def curves(rows, file, ylabel="survival", xlabel="days", events=False, note=""):
    """The curves of the groups in the column "group", with ranges, medians and what is counted below them."""
    rows = rows if "group" in rows else rows.assign(group="all")
    names = sorted(rows["group"].unique())
    fig, axes = figure(5.6, 4.4, nrows=3 if events else 2, height_ratios=[5, 1, 1] if events else [5, 1])
    ax, k, middle = axes[0], steps_of(rows), medians(rows)
    for color, name in zip(COLORS, names):
        own = k[k["group"] == name]
        t, s, low, high = (np.concatenate([[0 if c == "time" else 1], own[c]]) for c in ("time", "survival", "lower", "upper"))
        ax.step(t, s, where="post", color=color, label=name)
        ax.fill_between(t, low, high, step="post", color=color, alpha=0.15, linewidth=0)
        left = own[own["censored"] > 0]
        ax.plot(left["time"], left["survival"], "+", color=color)
    for m in middle["median"].dropna():
        ax.plot([0, m, m], [0.5, 0.5, 0], "--", color="#666666", linewidth=1)
    ax.set(xlabel=xlabel, ylabel=ylabel, ylim=(0, 1.02), xlim=(0, None))
    ax.text(0.02, 0.04, note, transform=ax.transAxes)
    if len(names) > 1:
        ax.legend(loc="upper right")
    counts = [("still followed", lambda d, t: (d["time"] >= t).sum()), ("with the event so far", lambda d, t: ((d["time"] <= t) & (d["event"] == 1)).sum())]
    for below, (title, count) in zip(axes[1:], counts):
        below.set(xlim=ax.get_xlim(), ylim=(-0.5, len(names) - 0.5), yticks=range(len(names)), yticklabels=names, xticks=[])
        below.set_title(title, fontsize=9, loc="left")
        below.spines[:].set_visible(False)
        for i, name in enumerate(names):
            for t in ax.get_xticks():
                if t <= ax.get_xlim()[1]:
                    below.text(t, i, count(rows[rows["group"] == name], t), ha="center", va="center", fontsize=9)
    save(fig, file)


# Who was followed, and for how long?
CHANGING = ["Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins", "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site", "Translation_Start_Site"]
everything = pd.read_csv("data/tcga_laml.maf.gz", sep="\t")
maf = everything[everything["Variant_Classification"].isin(CHANGING)]
patients = everything["Tumor_Sample_Barcode"].unique()
clinical = pd.read_csv("data/tcga_laml_annot.tsv", sep="\t")
followed = clinical.set_axis(["patient", "type", "time", "event"], axis=1)
followed = followed[followed["patient"].isin(patients) & np.isfinite(followed["time"])]
print(len(followed), "patients have a time;", followed["event"].sum(), "died")

# Do patients with a changed DNMT3A live as long?
by_gene = maf.groupby("Hugo_Symbol")["Tumor_Sample_Barcode"].agg(variants="size", patients="nunique").reset_index(names="gene")
genes = by_gene.sort_values(["patients", "variants"], ascending=False, kind="stable")
who = maf.groupby("Hugo_Symbol")["Tumor_Sample_Barcode"].agg(set)


def split_by(group):
    return followed.assign(group=np.where(followed["patient"].isin(group), "changed", "unchanged"))


def medians_of(what, group):
    m = medians(split_by(group))
    return m.assign(group=what + ": " + m["group"])


one = medians_of("DNMT3A", who["DNMT3A"])
print(one)
curves(split_by(who["DNMT3A"]), "dnmt3a.svg")

# What about two changes in the same patient?
out = []
for a, b in combinations(genes["gene"].head(20), 2):
    both = who[a] & who[b]
    if len(both) >= 5:
        rows = split_by(both)
        x = (rows["group"] == "changed").astype(float)
        cox = PHReg(rows["time"], x, status=rows["event"], ties="efron").fit()
        lower, upper = np.exp(cox.conf_int()[0])
        out.append({"pair": " + ".join(sorted([a, b])), "changed": int(x.sum()), "unchanged": int((1 - x).sum()), "hazard_ratio": np.exp(cox.params[0]), "lower": lower, "upper": upper, "p": survdiff(rows["time"], rows["event"], rows["group"])[1]})
pairs = pd.DataFrame(out).sort_values("p")
pairs["p_adjusted"] = false_discovery_control(pairs["p"])
print(pairs)
pairs.to_csv("pairs.csv", index=False)
fig, ax = figure(6, 3.8)
ax.errorbar(pairs["hazard_ratio"], pairs["pair"], xerr=[pairs["hazard_ratio"] - pairs["lower"], pairs["upper"] - pairs["hazard_ratio"]], fmt="o", color="black")
ax.axvline(1, color="black", linestyle="--")
ax.set(xscale="log", xlabel="hazard ratio")
ax.invert_yaxis()
save(fig, "pairs.svg")

# How do patients with both FLT3 and DNMT3A fare?
both = who["FLT3"] & who["DNMT3A"]
two = medians_of("both", both)
print(two)
curves(split_by(both), "both.svg")
pd.concat([one, two]).to_csv("medians.csv", index=False)

# Is the median time of the guide the same?
print(split_by(who["DNMT3A"]).groupby("group")["time"].median())

# Are these the numbers of the maftools guide?
# The course's own code gave the printed numbers; the BioLang program compares with them.
