"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings

import statsmodels.formula.api as smf

warnings.simplefilter("ignore")
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def mixed(formula, rows, groups, slopes="1", parts=None, reml=True):
    """A mixed model, fitted again from where it stopped until it no longer gets better."""
    model = smf.mixedlm(formula, rows, groups=groups, re_formula=slopes, vc_formula=parts)
    m = model.fit(reml=reml, method=["bfgs", "nm"])
    for _ in range(6):
        again = model.fit(reml=reml, start_params=m.params_object, method="nm", maxiter=4000)
        done, m = again.llf - m.llf < 1e-9, again if again.llf >= m.llf else m
        if done:
            break
    return m


def fixed_of(what, m):
    names = [n.replace("[T.", "").replace("]", "").replace("Intercept", "(Intercept)") for n in m.fe_params.index]
    return pd.DataFrame({"term": [f"{what}: {n}" for n in names], "estimate": m.fe_params.values, "error": m.bse_fe.values, "t": (m.fe_params / m.bse_fe).values})


def spread_of(what, m, names):
    """The variances under the given names: those of the groups, of the parts, and what is left."""
    v = np.concatenate([np.diag(np.asarray(m.cov_re)) if m.k_re else [], m.vcomp, [m.scale]])
    return pd.DataFrame({"term": [f"{what}: {n}" for n in [*names, "Residual"]], "variance": v, "sd": np.sqrt(v)})


def fit_row(what, m):
    return {"model": what, "n": int(m.nobs), "criterion": -2 * m.llf}


def compare(what, large, small, df):
    """The likelihood ratio test of a model against a smaller one, both fitted by maximum likelihood."""
    chi2 = max(0, 2 * (large.llf - small.llf))
    return {"test": what, "chi2": chi2, "df": df, "p": stats.chi2.sf(chi2, df)}


def crossed(formula, rows, *groups, reml=True):
    """Crossed random heights: to statsmodels all rows are one group, with a part for each column."""
    return mixed(formula, rows.assign(all=1), "all", "0", {g: f"0 + C({g})" for g in groups}, reml)


# Nested or crossed?
words = pd.read_csv("data/stroop.csv")
print(words.groupby("item")["subject"].nunique().agg(["min", "max"]))
fig, ax = figure()
persons = sorted(words["subject"].unique())
for shift, color, (name, own) in zip((-0.2, 0.2), COLORS, words.groupby("congruency")):
    box = ax.boxplot([own.loc[own["subject"] == s, "reaction_time"] for s in persons], positions=np.arange(len(persons)) + shift, widths=0.35)
    for part in box.values():
        plt.setp(part, color=color)
    ax.plot([], [], color=color, label=name)
ax.set(xlabel="subject", ylabel="reaction time (ms)", xticks=range(len(persons)), xticklabels=persons)
ax.legend(fontsize=7)
save(fig, "stroop.svg")

# How are crossed groups written?
print("statsmodels cannot give the persons a slope beside crossed words; see the R program")

# What if not every pair was measured?
worn = pd.read_csv("data/abrasion.csv")
fig, ax = figure(4.2)
image = ax.imshow(worn.pivot(index="run", columns="position", values="wear"), origin="lower", extent=(0.5, 4.5, 0.5, 4.5), aspect="auto", cmap="Blues_r")
for _, r in worn.iterrows():
    ax.text(r["position"], r["run"], r["material"], ha="center", va="center", fontsize=14)
ax.set(xlabel="position", ylabel="run", xticks=range(1, 5), yticks=range(1, 5))
fig.colorbar(image, label="wear")
save(fig, "square.svg")
wear = crossed("wear ~ material", worn, "run", "position")
print(wear.summary())

# What if there is no question but the scatter?
plates = pd.read_csv("data/Penicillin.csv")
halo = crossed("diameter ~ 1", plates, "sample", "plate")
print(halo.summary())
fig, ax = figure(6.4)
shift = np.random.default_rng(1).uniform(-0.2, 0.2, len(plates))
at = plates["plate"].map(sorted(plates["plate"].unique()).index)
for color, (name, own) in zip([*COLORS, "#4a3aa7", "#d03b3b"], plates.groupby("sample")):
    ax.plot(at[own.index] + shift[own.index], own["diameter"], "o", color=color, markersize=4, label=name)
    ax.plot(at[own.index], halo.fittedvalues[own.index], color=color)
ax.set(xlabel="plate", ylabel="diameter", xticks=range(24), xticklabels=sorted(plates["plate"].unique()))
ax.legend(fontsize=7)
save(fig, "penicillin.svg")

# Do people speak higher when they are polite?
voices = pd.read_csv("data/politeness.csv").dropna().reset_index(drop=True)
pitch = crossed("pitch ~ gender * context", voices, "sentence", "subject")
print(pitch.summary())
small, added, plain = (crossed(f"pitch ~ {terms}", voices, "sentence", "subject", reml=False) for terms in ("gender * context", "gender + context", "gender"))
tests = pd.DataFrame([compare("pitch: interaction", small, added, 1), compare("pitch: context", added, plain, 1)])
print(tests)
voices["who"] = voices["gender"] + " " + voices["context"]
fig, ax = figure()
places = sorted(voices["who"].unique())
for color, (gender, own) in zip(COLORS, voices.groupby("gender")):
    ax.plot(own["who"].map(places.index), own["pitch"], "o", color=color, alpha=0.7, markersize=4, label=gender)
    for _, pair in own.groupby(["sentence", "subject"]):
        pair = pair.sort_values("who")
        ax.plot(pair["who"].map(places.index), pitch.fittedvalues[pair.index], color=color, alpha=0.5, linewidth=1)
    middle = own.groupby("who")["pitch"].mean()
    ax.plot([places.index(w) for w in middle.index], middle, "o", color=color, markersize=10)
ax.set(ylabel="pitch", xticks=range(4), xticklabels=places)
ax.legend(title="gender")
save(fig, "pitch.svg")
fits = {"wear": (wear, ["position", "run"]), "penicillin": (halo, ["plate", "sample"]), "pitch": (pitch, ["sentence", "subject"])}
pd.concat([fixed_of(n, m) for n, (m, _) in fits.items()]).to_csv("fixed.csv", index=False)
pd.concat([spread_of(n, m, names) for n, (m, names) in fits.items()]).to_csv("spread.csv", index=False)
tests.to_csv("tests.csv", index=False)

# Why do some digits differ from the course?
print(f"criterion of the penicillin model: {-2 * halo.llf:.6f}")

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
