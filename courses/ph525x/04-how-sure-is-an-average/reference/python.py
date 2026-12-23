"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm, t, ttest_ind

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

    def sample_back(self, values, size):
        """R's sample(replace = TRUE)."""
        return np.array([values[self.below(len(values))] for _ in range(size)])

    def sample(self, values, size):
        """R's sample(): what is drawn leaves the pool, and the last one takes its place."""
        pool, picked = list(values), []
        for left in range(len(pool), len(pool) - size, -1):
            k = self.below(left)
            picked.append(pool[k])
            pool[k] = pool[left - 1]
        return np.array(picked)


# Take a sample of 30 mice.
r = RandomR(1)
mice = pd.read_csv("data/mice_pheno.csv")
population = mice.Bodyweight[(mice.Sex == "F") & (mice.Diet == "chow")].to_numpy()
mu = population.mean()
first = r.sample(population, 30)


def error(v):
    return v.std(ddof=1) / np.sqrt(len(v))


print(f"mean of all {len(population)} mice: {mu:.3f} g; of a sample of 30: {first.mean():.3f} g, standard error {error(first):.3f} g")

# Build the interval.
print(f"share of the normal curve within 2 SDs: {norm.cdf(2) - norm.cdf(-2):.4f}")
by_normal = norm.ppf(0.975)


def interval(v, limit):
    low, high = v.mean() - limit * error(v), v.mean() + limit * error(v)
    return low, high, int(low <= mu <= high)


one = interval(first, by_normal)
print(f"95% confidence interval: {one[0]:.3f} to {one[1]:.3f} g; the true mean is {'inside' if one[2] else 'outside'}")


# Repeat it 250 times.
def repeated(n, limit, name):
    rows = [interval(r.sample(population, n), limit) for _ in range(250)]
    fig, ax = plt.subplots(figsize=(7, 8), layout="constrained")
    ax.axvline(mu, color="black", linewidth=1)
    ax.hlines(range(1, 251), [low for low, _, _ in rows], [high for _, high, _ in rows], colors=["#1B9E77" if c else "#D95F02" for _, _, c in rows], linewidth=1)
    ax.set(xlabel="weight", ylabel="interval", xlim=(mu - 7.3, mu + 7.3), ylim=(-8, 259))
    fig.savefig(f"intervals_{name}.svg")
    print(f"{name}: {sum(c for _, _, c in rows)} of 250 intervals hold the true mean")
    return [(f"{name} {i}", *row) for i, row in enumerate(rows, 1)]


large = repeated(30, by_normal, "n30")

# Try it with 5 mice.
small = repeated(5, by_normal, "n5")

# Use the t-distribution.
print(f"limits for 95%: {by_normal:.3f} by the normal curve, {t.ppf(0.975, 4):.3f} by the t-distribution with 4 degrees of freedom")
small_t = repeated(5, t.ppf(0.975, 4), "n5_t")

# Count ten thousand intervals.
coverage = pd.DataFrame([{"what": what, "limit": limit, "covered": np.mean([interval(draw(population, n), limit)[2] for _ in range(10000)])} for what, n, limit, draw in (
    ("30 mice, normal curve", 30, by_normal, r.sample), ("5 mice, normal curve", 5, by_normal, r.sample),
    ("5 mice, t-distribution", 5, t.ppf(0.975, 4), r.sample), ("30 mice put back, t-distribution", 30, t.ppf(0.975, 29), r.sample_back))])
for c in coverage.itertuples():
    print(f"{c.what}: {100 * c.covered:.1f}% of 10000 intervals hold the true mean")

# Read a p-value from an interval.
diet = pd.read_csv("data/femaleMiceWeights.csv")
test = ttest_ind(diet.Bodyweight[diet.Diet == "hf"], diet.Bodyweight[diet.Diet == "chow"], equal_var=False)
diets = pd.DataFrame([(f"{100 * level:.0f}%", *test.confidence_interval(level)) for level in (0.95, 0.9)], columns=["level", "low", "high"])
for d in diets.itertuples():
    print(f"difference of the diets, {d.level} interval: {d.low:.3f} to {d.high:.3f} g")
print(f"p-value: {test.pvalue:.4f}")

# Save the results.
pd.DataFrame([("one sample", *one), *large, *small, *small_t], columns=["row", "low", "high", "covered"]).to_csv("intervals.csv", index=False)
coverage.to_csv("coverage.csv", index=False)
diets.to_csv("diets.csv", index=False)
print("saved intervals.csv coverage.csv diets.csv")
