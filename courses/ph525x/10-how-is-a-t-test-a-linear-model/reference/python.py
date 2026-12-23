"""The same questions with NumPy, pandas, SciPy, statsmodels and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import ttest_ind

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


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


# Look at the two diets.
mice = pd.read_csv("data/femaleMiceWeights.csv")
chow, hf = (mice.Bodyweight[mice.Diet == diet] for diet in ("chow", "hf"))
print(f"chow: {len(chow)} mice, mean {chow.mean():.2f} g")
print(f"hf: {len(hf)} mice, mean {hf.mean():.2f} g")
r = RandomR(1)


def strip(file, draw=lambda ax: None):
    fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
    for i, weights in enumerate((chow, hf), 1):
        ax.plot(i - 0.1 + 0.2 * r.uniform(len(weights)), weights, "s", color="black", fillstyle="none", markersize=5)
    ax.set(title="Bodyweight over Diet", ylabel="Bodyweight", xticks=[1, 2], xticklabels=["chow", "hf"])
    draw(ax)
    fig.savefig(file)


strip("diets.svg")

# Turn the diet into numbers.
design = pd.DataFrame({"(Intercept)": 1, "Diethf": (mice.Diet == "hf").astype(int)})
print("columns of the design matrix:", *design.columns)
print("first mouse:", *design.iloc[0], "| last mouse:", *design.iloc[-1])

# Solve for the coefficients.
X, y = design.to_numpy(), mice.Bodyweight.to_numpy()
beta = np.linalg.inv(X.T @ X) @ X.T @ y
print(f"by matrices: {beta[0]:.4f} and {beta[1]:.4f}")
print(f"by the means: {chow.mean():.4f} and {hf.mean() - chow.mean():.4f}")

# Let lm do the work.
fit = smf.ols("Bodyweight ~ Diet", mice).fit()
rows = pd.DataFrame({"term": design.columns, "estimate": fit.params.values, "std_error": fit.bse.values, "t": fit.tvalues.values, "p": fit.pvalues.values})
for c in rows.itertuples():
    print(f"{c.term}: {c.estimate:.4f}, standard error {c.std_error:.4f}, t {c.t:.3f}, p-value {c.p:.2g}")
print(f"the diet explains {100 * fit.rsquared:.1f}% of the variance")

# See the coefficients as arrows.
start, top = fit.params.iloc[0], fit.params.sum()


def arrows(ax):
    ax.axhline(0, color="black", linewidth=1)
    for x, low, high, term, color in ((0.75, 0, start, "(Intercept)", "#1B9E77"), (1.75, start, top, "Diethf", "#D95F02")):
        ax.axhline(high, color=color, linewidth=1)
        ax.annotate("", (x, high), (x, low), arrowprops={"arrowstyle": "->", "color": color, "linewidth": 3, "shrinkA": 0, "shrinkB": 0})
        ax.plot([], [], color=color, linewidth=3, label=term)
    ax.set(xlim=(0, 3), ylim=(-1.6, 41.6))
    ax.legend(loc="center right")


strip("arrows.svg", arrows)

# Compare with the t-test.
equal, welch = ttest_ind(hf, chow), ttest_ind(hf, chow, equal_var=False)
print(f"t of the model {fit.tvalues.iloc[1]:.6f}, t of the t-test {equal.statistic:.6f}")
print(f"with equal variances: p-value {equal.pvalue:.4f}; Welch's test: p-value {welch.pvalue:.4f}")

# Save the results.
rows.to_csv("coefficients.csv", index=False)
pd.DataFrame({"mouse": range(1, len(y) + 1), "intercept": X[:, 0], "diethf": X[:, 1], "weight": y, "fitted": fit.fittedvalues, "residual": fit.resid}).to_csv("design.csv", index=False)
pd.DataFrame([("linear model", fit.tvalues.iloc[1], fit.df_resid, fit.pvalues.iloc[1])] + [(test, t.statistic, t.df, t.pvalue) for test, t in (("t-test with equal variances", equal), ("Welch's t-test", welch))], columns=["test", "t", "df", "p"]).to_csv("tests.csv", index=False)
print("saved coefficients.csv design.csv tests.csv")
