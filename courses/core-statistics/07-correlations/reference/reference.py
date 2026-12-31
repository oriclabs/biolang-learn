"""The lesson in pandas and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import itertools

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def scatter(rows, x, y, file):
    fig, ax = figure()
    ax.scatter(rows[x], rows[y], color="black", s=14)
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


def pairs(m):
    return pd.DataFrame([{"pair": f"{a} - {b}", "r": m.loc[a, b]} for a, b in itertools.combinations(m.columns, 2)])


def squares(m, file):
    m = m.sort_index().sort_index(axis=1)
    fig, ax = figure(len(m) + 1.6, 0.62 * len(m) + 0.9)
    at = ax.imshow(m, origin="lower", aspect="auto")
    ax.set_xticks(range(len(m)), m.columns)
    ax.set_yticks(range(len(m)), m.index)
    for (i, j), v in np.ndenumerate(m.to_numpy()):
        ax.text(j, i, round(v, 3), ha="center", va="center", color="black" if v > 0.6 else "white")
    fig.colorbar(at, label="cor")
    save(fig, file)


# Which of these four numbers go together?
arrests = pd.read_csv("data/CS3-usarrests.csv")
four = ["murder", "assault", "urban_pop", "robbery"]
scatter(arrests, "murder", "robbery", "murder_robbery.svg")
scatter(arrests, "assault", "urban_pop", "assault_urban.svg")
fig, axes = figure(7.6, 4.8, nrows=2, ncols=3)
for ax, (a, b) in zip(axes.flat, sorted(itertools.combinations(four, 2))):
    ax.scatter(arrests[a], arrests[b], color="black", s=14)
    ax.set_title(f"{a} - {b}")
save(fig, "every_pair.svg")

# How closely, in one number?
pearson = arrests[four].corr()
print(pearson)
squares(pearson, "arrests_cor.svg")

# And by ranks?
ranks = arrests[four].corr(method="spearman")
print(ranks)
pairs(pearson).assign(rho=pairs(ranks)["r"]).to_csv("arrests.csv", index=False)

# Which pairs of the states' numbers are strongest and weakest?
states = pd.read_csv("data/CS3-statedata.csv").drop(columns="state")
squares(states.corr(), "states_cor.svg")
state_pairs = pairs(states.corr()).assign(rho=pairs(states.corr(method="spearman"))["r"])
print(state_pairs.loc[[state_pairs["r"].idxmin(), state_pairs["r"].idxmax(), state_pairs["r"].abs().idxmin()]])

# Where do the two coefficients disagree?
state_pairs["difference"] = state_pairs["r"] - state_pairs["rho"]
state_pairs.to_csv("states.csv", index=False)
print(state_pairs.sort_values("difference", key=abs, ascending=False).head(5))
scatter(states, "area", "income", "area_income.svg")

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
