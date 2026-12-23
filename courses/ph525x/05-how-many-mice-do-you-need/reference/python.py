"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import nct, t, ttest_ind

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

    def below(self, n):
        """A whole number below n: as many random bits as n needs, again until they are below it."""
        need = int(n - 1).bit_length()
        while True:
            value = 0
            for _ in range(need // 16 + 1):
                value = value * 65536 + (int(self.bits.random_raw()) >> 16)
            value &= 2**need - 1
            if value < n:
                return value

    def sample(self, values, size):
        """R's sample(): what is drawn leaves the pool, and the last one takes its place."""
        pool, picked = list(values), []
        for left in range(len(pool), len(pool) - size, -1):
            k = self.below(left)
            picked.append(pool[k])
            pool[k] = pool[left - 1]
        return np.array(picked)


def picture(file, xlabel, ylabel, draw):
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    draw(ax)
    ax.set(xlabel=xlabel, ylabel=ylabel)
    fig.savefig(file)


# Miss a real difference.
mice = pd.read_csv("data/mice_pheno.csv")
chow, hf = (mice.Bodyweight[(mice.Sex == "F") & (mice.Diet == d)].to_numpy() for d in ("chow", "hf"))
print(f"true difference: {hf.mean() - chow.mean():.3f} g, {(hf.mean() - chow.mean()) / chow.mean() * 100:.1f}%")
r = RandomR(1)


def experiment(n):
    a = r.sample(hf, n)
    return ttest_ind(a, r.sample(chow, n), equal_var=False).pvalue


missed = experiment(5)
print(f"5 mice of each diet: p-value {missed:.4f}")

# Measure the power of 12 mice.
print(f"one experiment with 12 mice: {'significant' if experiment(12) < 0.05 else 'not significant'}")


def power(n, alpha):
    return np.mean([experiment(n) < alpha for _ in range(2000)])


twelve = power(12, 0.05)
print(f"12 mice of each diet: {100 * twelve:.1f}% of 2000 experiments are significant")

# Add more mice.
by_size = pd.DataFrame([(n, power(n, 0.05)) for n in range(5, 55, 5)], columns=["mice", "power"])
picture("power_by_size.svg", "mice of each diet", "power", lambda ax: ax.plot(by_size.mice, by_size.power, "o-", color="black", fillstyle="none"))
for p in by_size.itertuples():
    print(f"{p.mice} mice: power {p.power:.3f}")

# Be stricter.
by_alpha = pd.DataFrame([(alpha, power(30, alpha)) for alpha in (0.1, 0.05, 0.01, 0.001, 0.0001)], columns=["alpha", "power"])
picture("power_by_alpha.svg", "alpha", "power", lambda ax: ax.semilogx(by_alpha.alpha, by_alpha.power, "o-", color="black", fillstyle="none"))
for p in by_alpha.itertuples():
    print(f"alpha {np.format_float_positional(p.alpha)}: power {p.power:.3f}")

# Watch p-values shrink.
many = pd.DataFrame([(n, experiment(n)) for n in range(10, 210, 10) for _ in range(10)], columns=["mice", "pvalue"])


def shrinking_plot(ax):
    ax.semilogy(many.mice, many.pvalue, "o", color="black", fillstyle="none")
    for limit in (0.01, 0.05):
        ax.axhline(limit, color="red", linewidth=2)


picture("pvalues.svg", "sample size", "p-values", shrinking_plot)
shrinking = many.groupby("mice").pvalue.agg(median="median", largest="max").reset_index()
for s in shrinking[shrinking.mice.isin([10, 50, 100, 200])].itertuples():
    print(f"{s.mice} mice: median p-value {s.median:.1e}, largest {s.largest:.1e}")

# Report the size of the effect.
fed, control = r.sample(hf, 12), r.sample(chow, 12)
low, high = (g / control.mean() * 100 for g in ttest_ind(fed, control, equal_var=False).confidence_interval(0.95))


def cohens_d(a, b):
    return (a.mean() - b.mean()) / np.sqrt((a.var(ddof=1) + b.var(ddof=1)) / 2)


effect = (fed.mean() - control.mean()) / control.mean() * 100
print(f"12 mice: {effect:.1f}% heavier, 95% interval {low:.1f}% to {high:.1f}%; Cohen's d {cohens_d(fed, control):.2f}")
d = cohens_d(hf, chow)
print(f"all mice: Cohen's d {d:.2f}")


# Compare with the formula.
def formula(n):
    """The chance that a noncentral t passes one of the two limits."""
    limit, shift = t.ppf(0.975, 2 * n - 2), d * np.sqrt(n / 2)
    return nct.sf(limit, 2 * n - 2, shift) + nct.cdf(-limit, 2 * n - 2, shift)


needed = brentq(lambda n: formula(n) - 0.8, 2, 1000)
print(f"formula: power {formula(12):.3f} with 12 mice, {formula(50):.3f} with 50; for a power of 80% {needed:.1f} mice of each diet")

# Save the results.
by_size.assign(formula=[formula(n) for n in by_size.mice]).to_csv("power_by_size.csv", index=False)
by_alpha.to_csv("power_by_alpha.csv", index=False)
shrinking.to_csv("pvalues.csv", index=False)
pd.DataFrame({"what": ["p-value with 5 mice", "power with 12 mice", "effect in percent", "lower end", "upper end", "Cohen's d of 12 mice", "Cohen's d of all mice", "mice for a power of 80%"],
              "value": [missed, twelve, effect, low, high, cohens_d(fed, control), d, needed]}).to_csv("answers.csv", index=False)
print("saved power_by_size.csv power_by_alpha.csv pvalues.csv answers.csv")
