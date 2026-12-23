"""The same questions with NumPy, pandas, SciPy, rdata and matplotlib, written by us."""
import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy.stats import norm, t

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})
circles = {"marker": "o", "linestyle": "none", "color": "black", "fillstyle": "none", "markersize": 5, "markeredgewidth": 0.7}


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

    def normal(self, size):
        """R's rnorm(): two random numbers for each, sent through the normal quantiles."""
        u = self.uniform(2 * size)
        return norm.ppf((np.floor(2**27 * u[::2]) + u[1::2]) / 2**27)


# Compare the heights with a normal curve.
family = rdata.read_rda("data/father.son.rda")["father.son"]
fathers, sons = family.fheight, family.sheight
ps = (np.arange(100) + 0.5) / 100
percentiles = pd.DataFrame({"percentile": np.arange(100) + 0.5, "normal": norm.ppf(ps, fathers.mean(), fathers.std(ddof=0)), "height": np.quantile(fathers, ps)})
fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
ax.plot(percentiles.normal, percentiles.height, **circles)
ax.axline((68, 68), slope=1, color="black", linewidth=1)
ax.set(xlabel="Normal percentiles", ylabel="Height percentiles")
fig.savefig("percentiles.svg")
print(f"{len(fathers)} fathers: mean {fathers.mean():.2f} inches, SD {fathers.std(ddof=0):.3f}; the 10th percentile is {fathers.quantile(0.1):.2f}, by the normal curve {norm.ppf(0.1, fathers.mean(), fathers.std(ddof=0)):.2f}")


# See the plot for numbers that are normal.
def slope(v):
    low, high = np.quantile(v, [0.25, 0.75])
    return (high - low) / (2 * norm.ppf(0.75))


def qq(ax, v, title="Normal Q-Q Plot", xlabel="Theoretical quantiles", **limits):
    """The sorted values against those of a normal curve, with the line through the quartiles."""
    ax.plot(norm.ppf((np.arange(len(v)) + 0.5) / len(v)), np.sort(v), **circles)
    shown = ax.get_ylim()
    ax.axline((0, np.quantile(v, 0.25) + slope(v) * norm.ppf(0.75)), slope=slope(v), color="black", linewidth=1)
    ax.set(**({"title": title, "xlabel": xlabel, "ylabel": "Sample quantiles", "ylim": shown} | limits))


r = RandomR(1)
normal = r.normal(1000)
for v, file in ((fathers, "heights_qq.svg"), (normal, "normal_qq.svg")):
    fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
    qq(ax, v)
    fig.savefig(file)
shapes = pd.DataFrame([{"what": what, "slope": slope(v), "sd": v.std(ddof=1), "smallest": v.min(), "largest": v.max()} for what, v in (("heights", fathers), ("normal numbers", normal))])
for s in shapes.itertuples():
    print(f"{s.what}: from {s.smallest:.2f} to {s.largest:.2f}, SD {s.sd:.3f}, slope of the line {s.slope:.3f}")

# Recognize fat tails.
drawn = {df: t.ppf(r.uniform(1000), df) for df in (3, 6, 12, 30)}
fig, axes = plt.subplots(2, 2, figsize=(7.5, 7.5), layout="constrained")
for ax, (df, v) in zip(axes.flat, drawn.items()):
    qq(ax, v, f"d.f={df}", "t quantiles", ylim=(-6, 6))
fig.savefig("fat_tails.svg")
tails = pd.DataFrame([{"df": df, "slope": slope(v), "beyond": (abs(v) > 3).sum()} for df, v in drawn.items()])
for s in tails.itertuples():
    print(f"t with {s.df} degrees of freedom: {s.beyond} of 1000 numbers beyond 3, slope {s.slope:.3f}")

# Look at data that are not normal.
pay = pd.Series(rdata.read_rda("data/exec.pay.rda")["exec.pay"])
fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
left.hist(pay, bins=np.arange(0, 2700, 200), color="lightgrey", edgecolor="black")
left.set(title="Histogram of exec.pay", xlabel="exec.pay", ylabel="Frequency")
qq(right, pay)
fig.savefig("pay.svg")
within = (abs(pay - pay.mean()) < pay.std()).mean()
print(f"{len(pay)} chief executives: mean {pay.mean():.1f}, SD {pay.std():.1f}, median {pay.median():.0f}; {100 * within:.0f}% are within one SD of the mean")

# Draw a boxplot.
fig, ax = plt.subplots(figsize=(6, 6), layout="constrained")
ax.boxplot(pay, widths=0.3, medianprops={"color": "black"})
ax.set(ylabel="10,000s of dollars", ylim=(-15, 415), xticks=[])
fig.savefig("pay_box.svg")
low, high = pay.quantile([0.25, 0.75])
whisker = pay[pay <= high + 1.5 * (high - low)].max()
print(f"half of them earn {low:.1f} to {high:.1f}; {(pay > whisker).sum()} points lie beyond the whiskers, the largest at {pay.max():.0f}")

# Plot two measurements against each other.
correlation = fathers.corr(sons)
fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
ax.plot(fathers, sons, **circles)
ax.set(xlabel="Father's height in inches", ylabel="Son's height in inches", title=f"correlation = {correlation:.2g}")
fig.savefig("scatter.svg")
print(f"correlation of fathers and sons: {correlation:.4f}")

# Guess the height of a son.
groups = sons.groupby(fathers.round().astype(int))
strata = groups.agg(sons="size", mean="mean", median="median").rename_axis("inches").reset_index()
fig, ax = plt.subplots(figsize=(10.5, 5.25), layout="constrained")
ax.boxplot([g for _, g in groups], tick_labels=strata.inches, medianprops={"color": "black"})
fig.savefig("strata.svg")
z = (72 - fathers.mean()) / fathers.std()
guess = sons.mean() + correlation * z * sons.std()
print(f"all sons: {sons.mean():.2f} inches on average; sons of fathers of 72 inches: {groups.get_group(72).mean():.2f}")
print(f"a father of 72 inches is {z:.2f} SDs above the mean; the correlation predicts a son of {guess:.2f} inches")

# Look at single strata.
fig, axes = plt.subplots(2, 2, figsize=(7.5, 7.5), layout="constrained")
for ax, inches in zip(axes.flat, (63, 66, 69, 72)):
    some = groups.get_group(inches)
    qq(ax, some, f"X={inches} strata", ylim=(sons.min() - 0.8, sons.max() + 0.8), xlim=(-2.7, 2.7))
    print(f"fathers of {inches} inches: {len(some)} sons, SD {some.std():.2f}")
fig.savefig("strata_qq.svg")
print(f"all sons have an SD of {sons.std():.2f}; the correlation predicts {np.sqrt(1 - correlation**2) * sons.std():.2f} within a stratum")

# Find the line through the averages.
x, y = ((v - v.mean()) / v.std() for v in (fathers, sons))
averages = y.groupby((x * 4).round() / 4 + 0).mean().rename_axis("father").rename("son").reset_index()
fig, ax = plt.subplots(figsize=(7, 7), layout="constrained")
ax.plot(averages.father, averages.son, **circles)
ax.axline((0, 0), slope=correlation, color="black", linewidth=1)
ax.set(xlabel="father, in SDs", ylabel="average of the sons, in SDs", ylim=(averages.father.min() - 0.2, averages.father.max() + 0.2))
fig.savefig("averages.svg")
print(f"the line rises by {correlation:.3f} SDs of the sons for each SD of the fathers; {100 * correlation**2:.0f}% of the variance is explained")

# Save the results.
percentiles.to_csv("percentiles.csv", index=False)
shapes.to_csv("shapes.csv", index=False)
tails.to_csv("tails.csv", index=False)
strata.to_csv("strata.csv", index=False)
averages.assign(father=(averages.father + 0).map("{:g}".format)).to_csv("averages.csv", index=False)
pd.DataFrame([("mean", pay.mean()), ("sd", pay.std()), ("median", pay.median()), ("lower end of the box", low), ("upper end of the box", high), ("end of the upper whisker", whisker), ("points beyond", (pay > whisker).sum()), ("largest", pay.max())],
             columns=["what", "value"]).to_csv("pay.csv", index=False)
pd.DataFrame([("correlation", correlation), ("mean of the sons", sons.mean()), ("sons of fathers of 72 inches", groups.get_group(72).mean()), ("SDs above the mean", z), ("predicted height", guess)],
             columns=["what", "value"]).to_csv("answers.csv", index=False)
print("saved percentiles.csv shapes.csv tails.csv pay.csv strata.csv averages.csv answers.csv")
