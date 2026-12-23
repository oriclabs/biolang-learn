"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
from itertools import combinations
from math import comb

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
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


# Read the weights.
mice = pd.read_csv("data/femaleMiceWeights.csv")
chow, hf = (mice.Bodyweight[mice.Diet == d].to_numpy() for d in ("chow", "hf"))
print(f"12 mice of each diet: a difference of {hf.mean() - chow.mean():.3f} g")

# Shuffle the diets.
r = RandomR(1)


def shuffled(a, b):
    both, n = np.concatenate([a, b]), len(a)
    mixed = [r.sample(both, 2 * n) for _ in range(1000)]
    return np.array([m[n:].mean() - m[:n].mean() for m in mixed])


def picture(differences, observed, step, file):
    edges = np.arange(np.floor(differences.min() / step), np.ceil(differences.max() / step) + 1) * step
    fig, ax = plt.subplots(figsize=(7, 5), layout="constrained")
    ax.hist(differences, bins=edges, color="lightgrey", edgecolor="black")
    ax.axvline(observed, color="red", linewidth=2)
    ax.set(title="Histogram of avgdiff", xlabel="avgdiff", ylabel="Frequency")
    fig.savefig(file)


twelve = shuffled(chow, hf)
picture(twelve, hf.mean() - chow.mean(), 1, "shuffled_12.svg")


# Count the larger differences.
def judge(differences, a, b):
    observed = b.mean() - a.mean()
    large = int((abs(differences) > abs(observed)).sum())
    return observed, large, (large + 1) / (len(differences) + 1), ttest_ind(b, a, equal_var=False).pvalue


with12 = judge(twelve, chow, hf)
print(f"{with12[1]} of 1000 shuffled differences are larger: p-value {with12[2]:.4f}; the t-test gives {with12[3]:.4f}")

# Do it with 5 mice.
chow5, hf5 = r.sample(chow, 5), r.sample(hf, 5)
five = shuffled(chow5, hf5)
with5 = judge(five, chow5, hf5)
picture(five, with5[0], 1, "shuffled_5.svg")
print(f"5 mice of each diet: a difference of {with5[0]:.3f} g; {with5[1]} shuffled differences are larger: p-value {with5[2]:.4f}; the t-test gives {with5[3]:.4f}")

# Try every split.
ten = np.concatenate([chow5, hf5])
splits = np.array([(ten.sum() - 2 * sum(c)) / 5 for c in combinations(ten, 5)])
as_large = (abs(splits) >= abs(with5[0]) - 1e-9).sum()
print(f"{len(splits)} ways to split 10 mice in two groups; {as_large} give a difference at least as large: exact p-value {as_large / len(splits):.4f}")
smallest = pd.DataFrame([(n, comb(2 * n, n), 2 / comb(2 * n, n)) for n in range(2, 7)], columns=["mice", "splits", "smallest"])
for s in smallest.itertuples():
    print(f"{s.mice} mice of each: {s.splits} splits, smallest possible p-value {s.smallest:.4f}")

# Save the results.
pd.DataFrame({"what": ["difference", "larger when shuffled", "p-value by shuffling", "p-value of the t-test"], "twelve": with12, "five": with5}).to_csv("tests.csv", index=False)
pd.DataFrame([(b, ((twelve > b) & (twelve <= b + 1)).sum(), ((five > b) & (five <= b + 1)).sum()) for b in range(-7, 7)], columns=["from", "twelve", "five"]).to_csv("shuffled.csv", index=False)
smallest.to_csv("smallest.csv", index=False)
print("saved tests.csv shuffled.csv smallest.csv")
