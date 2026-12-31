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



def one_way(rows):
    f, p = stats.f_oneway(*[own["crop"] for _, own in rows.groupby("irrigation")])
    return {"F": f, "df": len(rows) - rows["irrigation"].nunique(), "p": p}


# What was measured, and on what?
fields = pd.read_csv("data/irrigation.csv").rename(columns={"yield": "crop"})
levels = pd.DataFrame([{"what": c, "count": fields[c].nunique()} for c in ("field", "irrigation", "variety")])
print(levels)
fig, ax = figure()
for name, own in fields.groupby("variety"):
    ax.plot(own["field"], own["crop"], "o", label=name)
ax.set(xlabel="field", ylabel="yield")
ax.legend(title="variety")
save(fig, "fields.svg")

# What happens when every row counts?
rows_count = one_way(fields)
print(rows_count)

# What happens when every field counts once?
fields_count = one_way(fields.groupby(["field", "irrigation"], as_index=False)["crop"].mean())
print(fields_count)

# How alike are the rows of one field?
model = mixed("crop ~ irrigation * variety", fields, "field")
print(model.summary())
between, within = float(np.asarray(model.cov_re)[0, 0]), model.scale
alike = between / (between + within)

# What does a mixed model do with all rows?
simple = smf.ols("crop ~ irrigation * variety", fields).fit()
names = [n.replace("[T.", "").replace("]", "").replace("Intercept", "(Intercept)") for n in model.fe_params.index]
both = pd.DataFrame({"term": names, "estimate": model.fe_params.values, "error_rows": simple.bse.values, "error": model.bse_fe.values, "t": (model.fe_params / model.bse_fe).values})
print(both)

# How often would the wrong count mislead us?
rng = np.random.default_rng(1)
trials = []
for _ in range(1000):
    d = pd.DataFrame({"field": np.repeat(range(8), 2), "irrigation": np.repeat(range(4), 4)})
    d["crop"] = np.repeat(rng.normal(0, np.sqrt(between), 8), 2) + rng.normal(0, np.sqrt(within), 16)
    trials.append([one_way(d)["p"] < 0.05, one_way(d.groupby(["field", "irrigation"], as_index=False)["crop"].mean())["p"] < 0.05])
print(np.mean(trials, axis=0))
levels.to_csv("levels.csv", index=False)
pd.DataFrame([{"test": "every row", **rows_count}, {"test": "every field once", **fields_count}]).to_csv("tests.csv", index=False)
both.to_csv("fixed.csv", index=False)
pd.DataFrame({"what": ["variance between fields", "variance within fields", "share between fields", "worth in independent rows"], "value": [between, within, alike, len(fields) / (1 + alike)]}).to_csv("summary.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
