"""The same questions with NumPy, pandas, statsmodels and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})
DARK2 = ["#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666"]


class RandomR:
    """The random numbers of R's set.seed(seed): the same generator as NumPy's MT19937, begun as R begins it."""

    def __init__(self, seed):
        words = []
        for i in range(50 + 625):
            seed = (69069 * seed + 1) % 2**32
            words.append(seed)
        self.bits = np.random.MT19937()
        self.bits.state = {"bit_generator": "MT19937", "state": {"key": np.array(words[51:], dtype=np.uint32), "pos": 624}}

    def uniform(self, size):
        """R's runif()."""
        return self.bits.random_raw(size) * 2.3283064365386963e-10


def as_in_r(term):
    """statsmodels writes type[T.push] where R writes typepush."""
    return {"Intercept": "(Intercept)"}.get(term, term.replace("[T.", "").replace("[", "").replace("]", ""))


def table(fit, model=""):
    return pd.DataFrame({"term": [model + as_in_r(t) for t in fit.params.index], "estimate": fit.params.values, "std_error": fit.bse.values, "t": fit.tvalues.values, "p": fit.pvalues.values})


def matrix_image(file, fit, title):
    X = fit.model.exog
    fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
    ax.imshow(X, cmap="binary", vmin=0, vmax=2, aspect="auto", interpolation="none", extent=(0.5, X.shape[1] + 0.5, len(X) + 0.5, 0.5))
    ax.set(title=title, xticks=range(1, X.shape[1] + 1))
    fig.savefig(file)


def arrow(ax, at, low, high, color):
    ax.annotate("", (at - 0.25, high), (at - 0.25, low), arrowprops={"arrowstyle": "->", "color": color, "linewidth": 3, "shrinkA": 0, "shrinkB": 0})


def strips(file, sets, fit, draw, width=10.5):
    """The values of each group, the arrows that draw() adds, and a key of the terms."""
    fig, ax = plt.subplots(figsize=(width, 7), layout="constrained")
    for i, values in enumerate(sets.values(), 1):
        ax.plot(i - 0.1 + 0.2 * r.uniform(len(values)), values, "o", color="black", fillstyle="none", markersize=5)
    ax.axhline(0, color="black", linewidth=1)
    ax.set(xlim=(0, 11 if len(sets) == 8 else 3), ylim=(-0.08, 2.08), xticks=range(1, len(sets) + 1))
    ax.set_xticklabels(sets, rotation=90)
    for color, term in zip(DARK2, fit.params.index):
        ax.plot([], [], color=color, linewidth=3, label=as_in_r(term))
    draw(ax, fit.params.to_numpy())
    ax.legend(loc="center right")
    fig.savefig(file)


# Look at the friction of each leg.
spider = pd.read_csv("data/spider_wolff_gorb_2013.csv", skiprows=1)
spider["group"] = spider.leg + spider.type
sets = {name: g.friction.to_numpy() for name, g in spider.groupby("group")}
fig, ax = plt.subplots(figsize=(10.5, 7), layout="constrained")
boxes = ax.boxplot(sets.values(), widths=0.7, patch_artist=True, medianprops={"color": "black"}, tick_labels=sets)
for i, box in enumerate(boxes["boxes"]):
    box.set_facecolor("#E5E5E5" if i % 2 == 0 else "#666666")
ax.set(title="Comparison of friction coefficients of different leg pairs", ylabel="friction")
fig.savefig("friction.svg")
groups = pd.DataFrame([(name, len(v), v.mean(), v.std(ddof=1)) for name, v in sets.items()], columns=["group", "n", "mean", "sd"])
for g in groups.itertuples():
    print(f"{g.group}: {g.n} values, mean {g.mean:.4f}, SD {g.sd:.3f}")

# Compare push and pull for one leg.
one = smf.ols("friction ~ type", spider[spider.leg == "L1"]).fit()
print(f"leg pair L1: pull {one.params.iloc[0]:.4f}, push - pull {one.params.iloc[1]:.4f}, p-value {one.pvalues.iloc[1]:.2g}")
matrix_image("matrix_one.svg", one, "Model matrix for linear model with one variable")
r = RandomR(1)


def two_arrows(ax, b):
    ax.axhline(b[0], color=DARK2[0], linewidth=1)
    ax.axhline(b[0] + b[1], color=DARK2[1], linewidth=1)
    arrow(ax, 1, 0, b[0], DARK2[0])
    arrow(ax, 2, b[0], b[0] + b[1], DARK2[1])


strips("arrows_one.svg", {"pull": sets["L1pull"], "push": sets["L1push"]}, one, two_arrows, 7)

# Add the leg to the model.
two = smf.ols("friction ~ type + leg", spider).fit()
matrix_image("matrix_two.svg", two, "Model matrix for linear model with two factors")
b = two.params.to_numpy()
for c in table(two).itertuples():
    print(f"{c.term}: {c.estimate:.4f}, standard error {c.std_error:.4f}")
gaps = groups["mean"].to_numpy().reshape(4, 2) @ [-1, 1]
print(f"push - pull, each leg pair weighted by its size: {np.average(gaps, weights=groups.n[::2]):.4f}")
print(f"L1push: model {b[0] + b[1]:.4f}, mean of the data {sets['L1push'].mean():.4f}")


def all_arrows(ax, b):
    ax.axhline(b[0], color=DARK2[0], linewidth=1)
    arrow(ax, 1, 0, b[0], DARK2[0])
    arrow(ax, 2, b[0], b[0] + b[1], DARK2[1])
    for i in (2, 3, 4):
        at, leg = 2 * i, b[0] + b[i]
        arrow(ax, at - 1, b[0], leg, DARK2[i])
        ax.plot([at - 1.25, at - 0.25], [leg, leg], color=DARK2[i], linewidth=3)
        arrow(ax, at, leg, leg + b[1], DARK2[1])
        if len(b) == 8:
            arrow(ax, at, leg + b[1], leg + b[1] + b[i + 3], DARK2[i + 3])


strips("arrows_two.svg", sets, two, all_arrows)


# Compare two legs with a contrast.
def contrast(fit, weights):
    t = fit.t_test(weights)
    return float(t.effect[0]), float(t.sd[0, 0]), float(t.tvalue[0, 0]), float(t.pvalue)


weights = np.array([0, 0, -1, 1, 0])
legs = contrast(two, weights)
X = two.model.exog
Sigma = (two.resid**2).sum() / (len(X) - 5) * np.linalg.inv(X.T @ X)
print("weights of the coefficients:", *weights)
print(f"L3 - L2: {legs[0]:.4f}, standard error {legs[1]:.4f}, t {legs[2]:.2f}")
print(f"by matrices: {weights @ b:.4f}, standard error {np.sqrt(weights @ Sigma @ weights):.4f}")

# Let each leg have its own push.
full = smf.ols("friction ~ type * leg", spider).fit()
matrix_image("matrix_interactions.svg", full, "Model matrix for linear model with interactions")
for c in table(full).itertuples():
    print(f"{c.term}: {c.estimate:.4f}, standard error {c.std_error:.4f}, p-value {c.p:.2g}")
strips("arrows_interactions.svg", sets, full, all_arrows)

# Ask whether two legs differ in their push.
in_l2 = contrast(full, [0, 1, 0, 0, 0, 1, 0, 0])
print(f"push - pull in L2: {in_l2[0]:.4f}, standard error {in_l2[1]:.4f}")
l3_l2 = contrast(full, [0, 0, 0, 0, 0, -1, 1, 0])
print(f"push - pull in L3 against L2: {l3_l2[0]:.4f}, standard error {l3_l2[1]:.4f}, p-value {l3_l2[3]:.2g}")

# Ask about all legs at once.
variance = sm.stats.anova_lm(full).reset_index(names="term")
for v in variance[:3].itertuples():
    print(f"{v.term}: df {v.df:.0f}, sum of squares {v.sum_sq:.3f}, F {v.F:.1f}, p-value {v[6]:.2g}")
before = ((spider.friction - spider.friction.mean()) ** 2).sum()
after = ((spider.friction - spider.groupby("type").friction.transform("mean")) ** 2).sum()
print(f"sum of squares: {before:.3f} with the mean only, {after:.3f} with the type, {before - after:.3f} less")

# Give each group its own mean.
means = smf.ols("friction ~ 0 + group", spider).fit()
matrix_image("matrix_groups.svg", means, "Model matrix for linear model with group variable")


def from_zero(ax, b):
    for i, mean in enumerate(b):
        arrow(ax, i + 1, 0, mean, DARK2[i])


strips("arrows_groups.svg", sets, means, from_zero)
g_l2 = contrast(means, [0, 0, -1, 1, 0, 0, 0, 0])
g_l3_l2 = contrast(means, [0, 0, 1, -1, -1, 1, 0, 0])
print(f"push - pull in L2: {g_l2[0]:.4f}; in L3 against L2: {g_l3_l2[0]:.4f}, p-value {g_l3_l2[3]:.2g}")

# Save the results.
groups.to_csv("groups.csv", index=False)
pd.concat([table(one, "one leg: "), table(two, "type + leg: "), table(full, "type * leg: ")]).to_csv("coefficients.csv", index=False)
questions = {"L3 - L2": legs, "push - pull in L2": in_l2, "push - pull in L3 against L2": l3_l2, "push - pull in L2, by groups": g_l2, "push - pull in L3 against L2, by groups": g_l3_l2}
pd.DataFrame([(q, *k) for q, k in questions.items()], columns=["question", "estimate", "std_error", "t", "p"]).to_csv("contrasts.csv", index=False)
variance.set_axis(["term", "df", "sum_sq", "mean_sq", "f", "p"], axis=1).replace({"term": {"Residual": "Residuals"}}).astype({"df": int}).to_csv("anova.csv", index=False)
print("saved groups.csv coefficients.csv contrasts.csv anova.csv")
