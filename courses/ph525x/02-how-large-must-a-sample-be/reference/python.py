"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

plt.rcParams.update({"font.family": "Arial"})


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


# Take all mice as the population.
mice = pd.read_csv("data/mice_pheno.csv")
chow, hf = (mice.Bodyweight[(mice.Sex == "F") & (mice.Diet == d)].to_numpy() for d in ("chow", "hf"))
populations = pd.DataFrame([{"diet": d, "mice": len(p), "mean": p.mean(), "sd": p.std(), "sample_sd": p.std(ddof=1)} for d, p in (("chow", chow), ("hf", hf))])
for p in populations.itertuples():
    print(f"{p.diet}: {p.mice} female mice, mean {p.mean:.3f} g, SD {p.sd:.4f}, with n - 1 {p.sample_sd:.4f}")
print(f"difference: {hf.mean() - chow.mean():.3f} g")

# Repeat an experiment ten thousand times.
r = RandomR(1)
print(f"one experiment with 12 mice each: a difference of {r.sample(hf, 12).mean() - r.sample(chow, 12).mean():.2f} g")
sizes, times = [3, 12, 25, 50], 10000


def repeated(experiment):
    return np.array([[experiment(n) for _ in range(times)] for n in sizes])


differences = repeated(lambda n: r.sample(hf, n).mean() - r.sample(chow, n).mean())


def line_through(v):
    """The line through the quartiles, as R's qqline draws it."""
    low, high = np.quantile(v, [0.25, 0.75])
    slope = (high - low) / (2 * norm.ppf(0.75))
    return slope, low + slope * norm.ppf(0.75)


def four_panels(results, titles, file):
    expected = norm.ppf((np.arange(times) + 0.5) / times)
    fig, axes = plt.subplots(2, 2, figsize=(7.5, 7.5), layout="constrained")
    for ax, v, title in zip(axes.flat, results, titles):
        ax.plot(expected, np.sort(v), "o", color="black", fillstyle="none", markersize=4, markeredgewidth=0.6)
        slope, intercept = line_through(v)
        low, high = ax.get_ylim()
        ax.axline((0, intercept), slope=slope, color="#D95F02")
        ax.set(title=title, xlabel="Theoretical quantiles", ylabel="Sample quantiles", ylim=(low, high))
    fig.savefig(file, dpi=100)


four_panels(differences, [f"N={n} Avg={v.mean():.3g} SD={v.std():.3g}" for n, v in zip(sizes, differences)], "differences.png")


# Compare the spread with what theory says.
def not_put_back(v, n):
    """No mouse is weighed twice in one sample, which makes the spread smaller."""
    return v.var() / n * (1 - (n - 1) / (len(v) - 1))


spread = pd.DataFrame([{"n": n, "mean": v.mean(), "sd": v.std(), "theory": np.sqrt(hf.var() / n + chow.var() / n), "slope": line_through(v)[0],
                        "exact": np.sqrt(not_put_back(hf, n) + not_put_back(chow, n))} for n, v in zip(sizes, differences)])
for s in spread.itertuples():
    print(f"n = {s.n}: mean {s.mean:.3f}, SD {s.sd:.4f}; theory {s.theory:.4f}, for mice that are not put back {s.exact:.4f}")


# Divide by the estimated standard error.
def ratio(a, b, n):
    y = r.sample(a, n)
    x = r.sample(b, n)
    return (y.mean() - x.mean()) / np.sqrt(y.var(ddof=1) / n + x.var(ddof=1) / n)


ratios = repeated(lambda n: ratio(hf, chow, n))
four_panels(ratios, sizes, "ratios.png")

# Count how often the normal curve would be wrong.
# The same without a difference: both groups from the chow mice.
no_diet = repeated(lambda n: ratio(chow, chow, n))
tails = pd.DataFrame([{"n": n, "mean": v.mean(), "sd": v.std(ddof=1), "slope": line_through(v)[0], "smallest": v.min(), "largest": v.max(),
                       "false_alarms": (abs(w) > 1.96).mean()} for n, v, w in zip(sizes, ratios, no_diet)])
for t in tails.itertuples():
    print(f"n = {t.n}: ratios from {t.smallest:.1f} to {t.largest:.1f}; without a diet {100 * t.false_alarms:.1f}% are beyond 1.96")

# Save the results.
populations.to_csv("populations.csv", index=False)
spread.to_csv("spread.csv", index=False)
tails.to_csv("tails.csv", index=False)
print("saved populations.csv spread.csv tails.csv")
