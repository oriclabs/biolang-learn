"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import warnings

import statsmodels.formula.api as smf

warnings.simplefilter("ignore")
from scipy.stats import norm

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


# What does a study look like before it exists?
mountains, caves, dragons, researchers = 5, 7, 30, 6
base, by_wing, metallic, noise = 70, 0.5, 12, 10
sd_mountain, sd_cave, sd_researcher = np.array([8, 0.8, 8]), 9, 10

# How does a computer roll dice?
state = 20


def dice():
    """The next number between 0 and 1."""
    global state
    state = 16807 * state % 2147483647
    return state / 2147483647


def normal(sd):
    """The next number of a normal distribution."""
    return norm.ppf(dice()) * sd


for _ in range(10):
    dice()
print([normal(1) for _ in range(5)])

# How can a mountain differ in three ways at once?
part = np.linalg.cholesky(np.array([[1, 0.8, 0.4], [0.8, 1, 0.6], [0.4, 0.6, 1]]))


def one_mountain():
    """Height, slope and effect of the scales of one mountain."""
    return sd_mountain * (part @ np.array([normal(1), normal(1), normal(1)]))


many = np.array([one_mountain() for _ in range(5000)])
r = np.corrcoef(many.T)
recipe = pd.DataFrame({
    "what": ["sd of the heights", "sd of the slopes", "sd of the effect of scales", "correlation of height and slope", "correlation of height and scales", "correlation of slope and scales"],
    "wanted": [8, 0.8, 8, 0.8, 0.4, 0.6],
    "made": [*many.std(axis=0, ddof=1), r[0, 1], r[0, 2], r[1, 2]],
})
print(recipe)
recipe.to_csv("recipe.csv", index=False)

# How is a dragon made?
of_mountain = [one_mountain() for _ in range(mountains)]
of_cave = [normal(sd_cave) for _ in range(mountains * caves)]
of_researcher = [normal(sd_researcher) for _ in range(researchers)]
rows = []
for i in range(mountains * caves * dragons):
    cave = i // dragons
    m, shiny = cave // caves, cave % 2
    who = int(dice() * researchers)
    wingspan = round(13 + dice() * 83)
    height, slope, scale = of_mountain[m]
    expected = base + height + of_cave[cave] + of_researcher[who] + (by_wing + slope) * wingspan + (metallic + scale) * shiny
    rows.append((i + 1, round(expected + normal(noise)), wingspan, ["chromatic", "metallic"][shiny], "ABCDE"[m], f"c{cave + 1}", ["AP", "RS", "LO", "CN", "YW", "KH"][who]))
made = pd.DataFrame(rows, columns=["dragon", "intelligence", "wingspan", "scales", "mountain", "cave", "researcher"])
print(made.head(10))
made.head(100).to_csv("dragons.csv", index=False)

# Do they look as planned?
fig, axes = plt.subplots(2, 3, figsize=(6.4, 4), sharex=True, sharey=True)
for ax, (name, own) in zip(axes.flat, made.groupby("mountain")):
    for scales, some in own.groupby("scales"):
        ax.plot(some["wingspan"], some["intelligence"], "o", alpha=0.5, markersize=3, label=scales)
    ax.set_title(name)
axes[0, 0].legend(fontsize=6)
axes.flat[5].set_axis_off()
fig.supxlabel("wingspan")
fig.supylabel("intelligence")
save(fig, "dragons.svg")

# Does the model find what we put in?
print("statsmodels has no direct way to fit crossed groups together with correlated slopes; see the R program")

# How many mountains does a study need?

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
