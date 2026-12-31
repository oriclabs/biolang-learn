"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings

import statsmodels.formula.api as smf

warnings.simplefilter("ignore")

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
    return pd.DataFrame({"term": [f"{what}: {n}" for n in names], "estimate": m.fe_params.values, "error": m.bse_fe.values, "z": (m.fe_params / m.bse_fe).values})


# What is wrong with a straight line?
# The variance between genotypes is zero, which leaves a model with populations only.
plants = pd.read_csv("data/Arabidopsis.csv").rename(columns={"total.fruits": "fruits"})
fig, ax = figure()
ax.hist(plants["fruits"], bins=np.arange(-2.5, plants["fruits"].max() + 5, 5), color="#595959")
ax.set(xlabel="fruits of a plant", ylabel="plants")
save(fig, "fruits.svg")
straight = mixed("fruits ~ nutrient + amd", plants, "popu")
print(straight.summary())
print(straight.fittedvalues.min(), straight.fittedvalues.max())
fixed_of("straight", straight).to_csv("straight.csv", index=False)

# How does a model count?
print("statsmodels has no mixed model for counts that is fitted by maximum likelihood; see the R program")

# Do the plants differ more than chance allows?

# What if the counts may scatter more?

# How many plants without fruit does each model expect?
print((plants["fruits"] == 0).sum(), "have none")

# Why are our errors larger than the course's?

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
