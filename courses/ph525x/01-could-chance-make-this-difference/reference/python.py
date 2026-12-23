"""The same questions with NumPy, pandas, SciPy, rdata and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy.stats import norm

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


def picture(file, xlabel="", ylabel="", title="", size=(7, 5)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
    return fig, ax, file


# Compare the two diets.
mice = pd.read_csv("data/femaleMiceWeights.csv")
chow, hf = (mice.Bodyweight[mice.Diet == d] for d in ("chow", "hf"))
observed = hf.mean() - chow.mean()
diets = mice.groupby("Diet").Bodyweight.agg(["count", "mean", "std", "min", "max"]).reset_index()
diets.columns = ["diet", "mice", "mean", "sd", "lightest", "heaviest"]
for d in diets.itertuples():
    print(f"{d.diet}: {d.mice} mice, mean {d.mean:.3f} g, from {d.lightest} to {d.heaviest} g")
print(f"difference: {observed:.3f} g, {100 * observed / chow.mean():.0f}%")

# Weigh other mice.
r = RandomR(1)
population = pd.read_csv("data/femaleControlsPopulation.csv").Bodyweight.to_numpy()
three = [r.sample(population, 12).mean() for _ in range(3)]
print(f"{len(population)} control mice; the means of three samples of 12: {', '.join(f'{m:.2f}' for m in three)} g")


# Let chance make the differences.
def chance():
    control = r.sample(population, 12)
    treatment = r.sample(population, 12)
    return treatment.mean() - control.mean()


print(f"one difference without a diet: {chance():.3f} g")
null = np.array([chance() for _ in range(10000)])
as_large = (null >= observed).sum()
print(f"{as_large} of 10000 differences are {observed:.2f} g or more: p-value {as_large / 10000}")

# Describe many numbers by their distribution.
heights = rdata.read_rda("data/father.son.rda")["father.son"].fheight.to_numpy()
ten = r.sample(heights, 10)
print(f"ten of the {len(heights)} fathers: {', '.join(f'{h:.1f}' for h in ten)} inches")
low, high = int(np.floor(heights.min())), int(np.ceil(heights.max()))
steps = np.linspace(low, high, 300)
fig, ax, file = picture("heights_ecdf.svg", "a (Height in inches)", "Pr(x <= a)")
ax.plot(steps, [(heights <= a).mean() for a in steps], color="black")
fig.savefig(file)
fig, ax, file = picture("heights.svg", "Height (in inches)", "Frequency", "Adult men heights")
ax.hist(heights, bins=np.arange(low, high + 1), color="lightgrey", edgecolor="black")
fig.savefig(file)
print(f"taller than 72 inches: {(heights > 72).sum()} men")

# Watch the null distribution grow.
hundred = pd.DataFrame({"number": range(1, 101), "difference": [chance() for _ in range(100)]})
column = hundred.difference.round().clip(-5, 5)
hundred["y"] = column.groupby(column).cumcount() + 1
fig, ax, file = picture("null_grows.svg", "Observed differences (grams)", "Frequency")
for x, y, d in zip(column, hundred.y, hundred.difference):
    ax.text(x, y, f"{round(d, 1) + 0:g}", ha="center", va="center")
ax.set(xlim=(-5.4, 5.4), ylim=(0, 40.5))
fig.savefig(file)

# Mark the difference of the diets.
fig, ax, file = picture("null.svg", "null", "Frequency", "Histogram of null")
ax.hist(null, bins=np.arange(-7, 8), color="lightgrey", edgecolor="black")
ax.axvline(observed, color="red", linewidth=2)
fig.savefig(file)

# Replace the simulation by a formula.
normal = norm.sf(observed, null.mean(), null.std(ddof=1))
print(f"the differences have mean {null.mean():.4f} and SD {null.std(ddof=1):.3f}; the normal curve gives a p-value of {normal:.4f}")

# Save the results.
diets.to_csv("diets.csv", index=False)
pd.DataFrame({"what": [f"mean of sample {i}" for i in range(1, 4)] + [f"height {i}" for i in range(1, 11)], "value": [*three, *ten]}).to_csv("picked.csv", index=False)
pd.DataFrame({"from": range(-7, 7), "count": [((null > b) & (null <= b + 1)).sum() for b in range(-7, 7)]}).to_csv("null.csv", index=False)
pd.DataFrame({"inches": range(low, high + 1), "share": [(heights <= a).mean() for a in range(low, high + 1)]}).to_csv("heights.csv", index=False)
hundred.to_csv("hundred.csv", index=False)
pd.DataFrame({"what": ["observed difference", "p-value, by counting", "mean of the differences", "SD of the differences", "p-value, by the normal curve"],
              "value": [observed, as_large / 10000, null.mean(), null.std(ddof=1), normal]}).to_csv("answers.csv", index=False)
print("saved diets.csv picked.csv null.csv heights.csv hundred.csv answers.csv")
