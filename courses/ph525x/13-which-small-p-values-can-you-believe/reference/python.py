"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import make_smoothing_spline
from scipy.optimize import brentq
from scipy.stats import false_discovery_control, ttest_ind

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
        self.ready = np.array([], dtype=np.uint64)

    def ahead(self, n):
        """The next n random numbers, without using them up."""
        if len(self.ready) < n:
            self.ready = np.concatenate([self.ready, self.bits.random_raw(max(n, 100_000))])
        return self.ready[:n]

    def below(self, n):
        """A whole number below n, for n up to 65536: as many random bits as n needs, again until they are below it."""
        mask = 2 ** int(n - 1).bit_length() - 1
        used = 0
        while True:
            used += 1
            value = (int(self.ahead(used)[-1]) >> 16) & mask
            if value < n:
                self.ready = self.ready[used:]
                return value

    def sample(self, values, size):
        """R's sample(): what is drawn leaves the pool, and the last one takes its place."""
        pool, picked = list(values), []
        for left in range(len(pool), len(pool) - size, -1):
            k = self.below(left)
            picked.append(pool[k])
            pool[k] = pool[left - 1]
        return np.array(picked)

    def sample_again(self, values, size):
        """R's sample(replace = TRUE), many at once."""
        mask = 2 ** int(len(values) - 1).bit_length() - 1
        value = (self.ahead(size * 2 + 1000) >> np.uint64(16)).astype(np.int64) & mask
        good = np.flatnonzero(value < len(values))[:size]
        self.ready = self.ready[good[-1] + 1:]
        return values[value[good]]


def picture(file, draw, size=(7, 5)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    draw(ax)
    fig.savefig(file)


# Test 10,000 diets that do nothing.
population = pd.read_csv("data/femaleControlsPopulation.csv").iloc[:, 0].to_numpy()
alpha, m = 0.05, 10_000


def one_by_one(r, n, effect):
    """Welch's test for each diet, the mice drawn as the other programs draw them."""
    control, treatment = np.empty((m, n)), np.empty((m, n))
    for i in range(m):
        control[i] = r.sample(population, n)
        treatment[i] = r.sample(population, n)
    return ttest_ind(treatment + effect[:, None], control, axis=1, equal_var=False).pvalue


none = (one_by_one(RandomR(1), 12, np.zeros(m)) < 0.05).sum()
print(f"no diet works: {none} of {m} tests are significant")

# Let one diet in ten work.
m0 = 9000
null = np.arange(m) < m0
effect = np.where(null, 0, 3)


def count(calls):
    return (null & calls).sum(), (~null & calls).sum()


r = RandomR(1)
pvals = one_by_one(r, 12, effect)
first = count(pvals < alpha)
print(f"false positives {first[0]} of {m0}, true positives {first[1]} of {m - m0}")
runs = pd.DataFrame([count(one_by_one(r, 12, effect) < alpha) for _ in range(10)], columns=["false_positives", "true_positives"], index=pd.RangeIndex(1, 11, name="run"))
v, s = runs.false_positives, runs.true_positives
print(f"ten more runs: false positives {v.min()} to {v.max()}, true positives {s.min()} to {s.max()}")

# Allow no mistake at all.
print(f"chance of a mistake in 10000 tests at 0.01: {1 - 0.99**10000:.4f}")
print(f"limits: Sidak {1 - (1 - alpha) ** (1 / m):.3g}, Bonferroni {alpha / m:.3g}")
bonferroni = count(pvals < alpha / m)
print(f"Bonferroni: false positives {bonferroni[0]}, true positives {bonferroni[1]}")
six = count(one_by_one(RandomR(1), 6, effect) < alpha / m)
print(f"Bonferroni with 6 mice: false positives {six[0]}, true positives {six[1]}")


# Accept a share of mistakes.
def experiment(r):
    controls = r.sample_again(population, 12 * m).reshape(12, m)
    treatments = r.sample_again(population, 12 * m).reshape(12, m) + effect
    return ttest_ind(controls, treatments).pvalue


def share(calls):
    return calls.sum(), (null & calls).sum() / max(calls.sum(), 1)


r = RandomR(1)
shares = np.array([share(experiment(r) < alpha)[1] for _ in range(200)])
square = (5.25, 5.25)


def histogram(title, x, bins, **options):
    def draw(ax):
        ax.hist(x, bins, color="lightgrey", edgecolor="black", **options)
        ax.set(title=title)
    return draw


picture("shares.svg", histogram("False positives among those called, Q", shares, 10), square)
print(f"p-value below 0.05: FDR {shares.mean():.3f}")
r = RandomR(1)
pvals = experiment(r)
for file, breaks in (("pvalues.svg", 20), ("pvalues_fine.svg", 100)):
    def draw(ax):
        ax.hist(pvals, breaks, range=(0, 1), color="white", edgecolor="black")
        ax.patches[0].set_facecolor("grey")
        ax.axhline(m0 / breaks, color="black")
        ax.set(xlabel="p-value", ylabel="tests")
    picture(file, draw)
tests = np.histogram(pvals, 20, (0, 1))[0]
print(f"p-values below 0.05: {tests[0]}, below 0.01: {(pvals < 0.01).sum()}")

# Choose the limit from the p-values.
ranks, ascending = np.arange(1, m + 1), np.sort(pvals)
fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
for ax, top, title in ((axes[0], m, "All tests"), (axes[1], 15, "Close-up")):
    ax.plot(ranks[:top], ascending[:top], "o", color="black", fillstyle="none")
    ax.plot(ranks[:top], ranks[:top] / m * alpha, color="black", linewidth=1)
    ax.set(title=title, xlabel="rank", ylabel="p-value")
fig.savefig("ranks.png")
k = ranks[ascending < ranks / m * alpha].max()
cutoff = ascending[k - 1]
print(f"Benjamini-Hochberg: {k} tests, p-values up to {cutoff:.2g}")
fdr = false_discovery_control(pvals)
print(f"FDR below 5%: {(fdr < 0.05).sum()} tests, below 50%: {(fdr < 0.5).sum()}; Bonferroni: {(pvals < alpha / m).sum()}")


def fdr_plot(ax):
    ax.loglog(pvals, fdr, "o", color="black", fillstyle="none")
    ax.axhline(alpha, color="black", linewidth=1)
    ax.axvline(cutoff, color="black", linewidth=1)
    ax.set(xlabel="p-value", ylabel="FDR")


picture("fdr.png", fdr_plot, square)

# Check that it keeps its promise.
res = np.array([share(false_discovery_control(experiment(r)) < alpha) for _ in range(200)])
picture("shares_bh.svg", histogram("False positives among those called, Q", res[:, 1], 10), square)
print(f"Benjamini-Hochberg at 5%: FDR {res[:, 1].mean():.3f}, no test called in {(res[:, 0] == 0).mean() * 100:.1f}% of the runs")

# Estimate how many tests are null.
pi0 = (pvals > 0.1).sum() / (0.9 * m)


def pi0_plot(ax):
    histogram("p-values", pvals, 20, density=True)(ax)
    ax.axhline(pi0, color="black")


picture("pi0.svg", pi0_plot)


def smooth_at_end(x, y, df):
    """The end of the smoothing spline with df degrees of freedom: the trace of the matrix that turns y into the fit."""
    unit = np.eye(len(x))

    def fit(log_lam, y):
        return make_smoothing_spline(x, y, lam=10**log_lam)(x)

    log_lam = brentq(lambda l: sum(fit(l, e)[i] for i, e in enumerate(unit)) - df, -10, 5)
    return fit(log_lam, y)[-1]


lambdas = np.arange(1, 20) * 0.05
spline = min(smooth_at_end(lambdas, np.array([(pvals >= l).mean() / (1 - l) for l in lambdas]), 3), 1)
q = spline * fdr
picture("qvalues.png", lambda ax: (ax.plot(pvals, q, "o", color="black", fillstyle="none"), ax.set(xlabel="p-value", ylabel="q-value")), square)
print(f"share of nulls: {pi0:.3f} with lambda 0.1, {spline:.3f} from the spline")
print(f"q-value below 5%: {(q < 0.05).sum()} tests, below 50%: {(q < 0.5).sum()}")

# Save the results.
runs.to_csv("runs.csv")
pd.DataFrame({"bar": [f"{i * 0.05:.2f}" for i in range(20)], "tests": tests}).to_csv("bars.csv", index=False)
best = np.argsort(pvals, kind="stable")[:15]
pd.DataFrame({"rank": range(1, 16), "test": best + 1, "p": pvals[best], "fdr": fdr[best], "q": q[best]}).to_csv("best.csv", index=False)
pd.DataFrame([("significant when no diet works", none), ("false positives", first[0]), ("true positives", first[1]), ("Bonferroni", sum(bonferroni)), ("Bonferroni with 6 mice", sum(six)),
              ("FDR of p below 0.05", shares.mean()), ("FDR of Benjamini-Hochberg", res[:, 1].mean()), ("tests of Benjamini-Hochberg", k), ("tests at an FDR of 50%", (fdr < 0.5).sum()),
              ("share of nulls", pi0), ("share of nulls from the spline", spline), ("tests with a q-value below 50%", (q < 0.5).sum())], columns=["what", "value"]).to_csv("answers.csv", index=False)
print("saved runs.csv bars.csv best.csv answers.csv")
