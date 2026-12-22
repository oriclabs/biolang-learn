"""The lesson in numpy, scipy, pandas and matplotlib, written by us: rdata reads the one R data
file, and the plots are matplotlib's own. Run from the lesson's folder, with data/ beside it."""
import itertools
import math
import warnings

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy.stats import norm

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED, PALE, GREY = "#569BBD", "#F05133", "#C6DEE9", "#D9D9D9"


def draw(file, plot, width=6, height=3.2, xlabel="", ylabel=""):
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    plot(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)


def steps(low, high, step):
    return np.linspace(low, high, round((high - low) / step) + 1)


def right_closed(values, breaks):
    """R's bins hold their right edge and numpy's their left: a value on an edge moves just below it."""
    values = np.asarray(values, dtype=float)
    return np.where(np.isin(values, breaks[1:]), np.nextafter(values, -np.inf), values)


def histogram(values, label, breaks, file):
    draw(file, lambda ax: ax.hist(right_closed(values, breaks), bins=breaks, color=BLUE, edgecolor="black"), xlabel=label, ylabel="Frequency")


def curve_plot(areas, marks, file, more=None):
    """The standard normal curve over areas (low, high, colour), with a word under some of its values."""
    def plot(ax):
        for low, high, colour in areas:
            x = np.linspace(low, high, 201)
            ax.fill_between(x, norm.pdf(x), color=colour, linewidth=0)
        if more:
            more(ax)
        x = np.linspace(-3.6, 3.6, 201)
        ax.plot(x, norm.pdf(x), color="black", linewidth=1)
        for value, words in marks:
            ax.text(value, -0.03, words, ha="center", va="center")
        ax.set_ylim(bottom=-0.05)
        ax.axis("off")
    draw(file, plot, 6, 2.6)

# Take a sample from a population.
cdc = pd.read_csv("data/cdc.csv")
sample = pd.read_csv("data/cdc.samp.csv")
mu = cdc.weight.mean()
print(f"population: {len(cdc)} adults, mean weight {mu:.1f} lbs, SD {cdc.weight.std():.2f}")
print(f"sample: {len(sample)} adults, mean weight {sample.weight.mean():.1f} lbs, SD {sample.weight.std():.2f}")
men = sample.weight[sample.gender == "m"]
women = sample.weight[sample.gender == "f"]
print(f"{len(men)} men {men.mean():.1f} lbs, {len(women)} women {women.mean():.1f} lbs: a difference of {men.mean() - women.mean():.1f}")
histogram(sample.weight, "Weight (lbs)", steps(100, 400, 20), "weight_sample.svg")
histogram(women, "Weight of women (lbs)", steps(100, 400, 20), "weight_women.svg")

# Watch sample means vary.
def pick(count, seed):
    """A small random number generator (Lehmer's, 1951), the same in every language, picks adults."""
    states = np.array(list(itertools.accumulate(range(count), lambda s, _: s * 48271 % 2147483647, initial=seed))[1:])
    return cdc.weight.to_numpy()[states * 20000 // 2147483647]
sizes = np.arange(1, 501)
growing = pd.DataFrame({"size": sizes, "mean": np.add.reduceat(pick(125250, 7), np.cumsum(sizes) - sizes) / sizes})
settled = growing[growing["size"].isin([10, 50, 100, 250, 500])]
for size, average in settled.to_numpy():
    print(f"a sample of {size:.0f}: mean weight {average:.1f}")
def by_size(ax):
    ax.plot(growing["size"], growing["mean"], color=BLUE, linewidth=0.8)
    ax.axhline(mu, color=RED, linestyle="--")
draw("means_by_size.svg", by_size, xlabel="Sample size", ylabel="Mean weight (lbs)")
# One sample in each row.
picked = pick(600000, 51).reshape(10000, 60)
means = picked.mean(axis=1)
means200 = pick(200000, 11).reshape(1000, 200).mean(axis=1)

sigma = cdc.weight.std()
def means_hist(values, size, step, top, file):
    """A histogram of sample means over bands 1, 2 and 3 standard errors to each side of the population's mean."""
    def plot(ax):
        for k, colour in [(3, "#F2F2F2"), (2, "#E6E6E6"), (1, GREY)]:
            ax.axvspan(mu - k * sigma / math.sqrt(size), mu + k * sigma / math.sqrt(size), color=colour, linewidth=0)
        breaks = steps(145, 196, step)
        ax.hist(right_closed(values, breaks), bins=breaks, color=BLUE, edgecolor="black", linewidth=0.5)
        ax.axvline(mu, color=RED)
        ax.set_xlim(148, 192)
        ax.set_ylim(0, top)
    draw(file, plot, xlabel="Sample mean (lbs)", ylabel="Frequency")
means_hist(means[:1000], 60, 1, 100, "means_1000.svg")
means_hist(means, 60, 0.5, 450, "means_10000.svg")
means_hist(means200, 200, 1, 160, "means_n200.svg")
def qq(ax):
    ax.scatter(norm.ppf((np.arange(1, 10001) - 0.5) / 10000), np.sort(means), s=6, color=BLUE)
    low, high = np.quantile(means, [0.25, 0.75])
    slope = (high - low) / (2 * norm.ppf(0.75))
    ends = np.array([-3.9, 3.9])
    ax.plot(ends, low + slope * (ends + norm.ppf(0.75)), color="black", linewidth=1)
draw("means_qq.svg", qq, 4.2, 3.4, "Theoretical quantiles", "Sample mean (lbs)")

# Measure the standard error.
spread = pd.DataFrame({"size": [60, 200], "samples": [10000, 1000], "mean": [means.mean(), means200.mean()], "sd": [means.std(ddof=1), means200.std(ddof=1)]})
spread["standard_error"] = sigma / np.sqrt(spread["size"])
for size, samples, average, sd, theory in spread.to_numpy():
    print(f"{samples:.0f} samples of {size:.0f}: mean of the means {average:.2f}, their SD {sd:.3f}, sigma / sqrt(n) {theory:.3f}")
def error(sd, n):
    return sd / np.sqrt(n)
print(f"standard error from the one sample: {error(sample.weight.std(), 60):.2f}")

# Build a confidence interval.
def z_star(level):
    """How many standard errors to each side hold this share of a normal distribution."""
    return norm.ppf(1 - (1 - level) / 2)
def interval(what, average, sd, n, level):
    margin = z_star(level) * error(sd, n)
    return {"what": what, "level": level, "lower": average - margin, "upper": average + margin}
def tell(i):
    print(f"{i['what']}, {100 * i['level']:.0f}%: {i['lower']:.2f} to {i['upper']:.2f}")
weight, weight_sd = sample.weight.mean(), sample.weight.std()
first = [interval("weight", weight, weight_sd, 60, 0.95), interval("weight of women", women.mean(), women.std(), len(women), 0.95)]
for i in first:
    tell(i)

ends = interval("", means, picked.std(axis=1, ddof=1), 60, 0.95)
all_intervals = pd.DataFrame({"sample": range(1, 10001), "mean": means, "lower": ends["lower"], "upper": ends["upper"]})
all_intervals["holds"] = np.where((all_intervals.lower <= mu) & (mu <= all_intervals.upper), "yes", "no")
shown = all_intervals.head(25)
print(f"intervals that hold the population's mean: {(shown.holds == 'yes').sum()} of the first 25, {(all_intervals.holds == 'yes').sum()} of 10000")
def bars(ax):
    colours = shown.holds.map({"yes": BLUE, "no": RED})
    ax.axvline(mu, color="black", linestyle="--", linewidth=1)
    ax.hlines(shown["sample"], shown.lower, shown.upper, colors=colours, linewidth=1.5)
    ax.scatter(shown["mean"], shown["sample"], color=colours, s=24, zorder=3)
    ax.set_xlim(140, 200)
draw("intervals_25.svg", bars, 6, 4.2, "Weight (lbs)", "Sample")

# Change the confidence level.
levels = [interval("weight", weight, weight_sd, 60, level) for level in (0.5, 0.99)]
for i in levels:
    tell(i)
print(f"z* for 50%, 95% and 99%: {z_star(0.5):.3f}, {z_star(0.95):.3f}, {z_star(0.99):.3f}")
def spans(ax):
    for z, y, words in [(1.96, 0.42, "95%: -1.96 to 1.96"), (2.576, 0.5, "99%: -2.58 to 2.58")]:
        ax.plot([-z, z], [y, y], color="black", linewidth=1)
        ax.text(0, y + 0.01, words, ha="center", va="bottom")
curve_plot([(-2.576, 2.576, PALE), (-1.96, 1.96, BLUE)], [(-2.576, "-2.58"), (-1.96, "-1.96"), (0, "0"), (1.96, "1.96"), (2.576, "2.58")], "choosing_z.svg", spans)
def one_sided(what, average, sd, n, side, level):
    """One-sided intervals have all of the remaining share on one side."""
    return {"what": what, "side": side, "level": level, "bound": average + (-1 if side == "at least" else 1) * norm.ppf(level) * error(sd, n)}
bounds = [one_sided("weight", weight, weight_sd, 60, "at least", 0.95), one_sided("weight", weight, weight_sd, 60, "at most", 0.99)]
for b in bounds:
    print(f"{b['what']}, {100 * b['level']:.0f}% confident: {b['side']} {b['bound']:.2f}")

# Estimate the average BMI.
nhanes = pd.read_csv("data/nhanes.samp.adult.csv")
histogram(nhanes.BMI, "BMI", steps(15, 70, 2.5), "bmi.svg")
# The largest value, 69.0, looks like an error of recording, so the book leaves it out.
bmi = nhanes.BMI[nhanes.BMI < 69]
print(f"BMI of {len(bmi)} adults: mean {bmi.mean():.1f}, SD {bmi.std():.1f}, standard error {error(bmi.std(), len(bmi)):.2f}")
bmi_interval = interval("BMI", bmi.mean(), bmi.std(), len(bmi), 0.95)
tell(bmi_interval)

# Test a hypothesis in five steps.
def test(what, average, claimed, sd, n, alternative):
    """The probability of a mean as far from the claimed value as this one, or farther."""
    t = (average - claimed) / error(sd, n)
    p = {"different": 2 * norm.cdf(-abs(t)), "less": norm.cdf(t), "more": norm.sf(t)}[alternative]
    return {"what": what, "alternative": alternative, "mean": average, "claimed": claimed, "t": t, "p": p}
excess = sample.weight - sample.wtdesire
print(f"weight minus desired weight: mean {excess.mean():.1f} lbs, SD {excess.std():.2f}")
wishes = [test("weight minus desired weight", excess.mean(), 0, excess.std(), 60, "different"), test("a mean of 7 lbs instead", 7, 0, excess.std(), 60, "different")]
for r in wishes:
    print(f"{r['what']}: t = {r['t']:.2f}, p = {r['p']:.6f}")
curve_plot([(-3.6, -1.06, BLUE), (1.06, 3.6, BLUE)], [(-1.06, "-t"), (0, "0"), (1.06, "t")], "p_two_sided.svg")
curve_plot([(2, 3.6, BLUE)], [(0, "0"), (2, "t")], "p_one_sided.svg")

# Test the mercury in tuna and the hours of sleep.
hours = nhanes.SleepHrsNight
print(f"sleep of {len(hours)} adults: mean {hours.mean():.2f} hours, SD {hours.std():.2f}")
asked = [test("mercury in tuna", 0.52, 0.5, 0.16, 23, "different"), test("hours of sleep", hours.mean(), 7, hours.std(), len(hours), "less"), test("hours of sleep", hours.mean(), 7, hours.std(), len(hours), "more")]
for r in asked:
    print(f"{r['what']}, {r['alternative']}: t = {r['t']:.3f}, p = {r['p']:.3f}")
mercury, sleep = asked[0]["t"], asked[1]["t"]
curve_plot([(-3.6, -mercury, BLUE), (mercury, 3.6, BLUE), (-3.6, -1.96, GREY), (1.96, 3.6, GREY)], [(-1.96, "-1.96"), (0, "0"), (mercury, f"t = {mercury:.3f}"), (1.96, "1.96")], "p_tuna.svg")
curve_plot([(-3.6, sleep, BLUE), (-3.6, norm.ppf(0.05), GREY)], [(norm.ppf(0.05), "-1.64"), (sleep, f"t = {sleep:.3f}"), (0, "0")], "p_sleep.svg")
curve_plot([(sleep, 3.6, BLUE)], [(sleep, f"t = {sleep:.3f}")], "p_sleep_more.svg")

# Compare tests with intervals.
tuna = interval("mercury in tuna, 21 fish", 0.53, 0.16, 21, 0.95)
print(f"mercury in 21 tuna, 95%: {tuna['lower']:.3f} to {tuna['upper']:.3f} ppm")
asleep = one_sided("hours of sleep", hours.mean(), hours.std(), len(hours), "at most", 0.95)
print(f"hours of sleep, 95% confident: at most {asleep['bound']:.2f}")

# Choose one side or two.
sides = [test("t = 1.80", 1.8, 0, 1, 1, alternative) for alternative in ("different", "more")]
for r in sides:
    print(f"t = 1.80, {r['alternative']}: p = {r['p']:.3f}")
def at_t(ax):
    ax.plot([1.8, 1.8], [0, 0.28], color=RED)
    ax.text(1.8, 0.29, "t = 1.80", color=RED, ha="center", va="bottom")
curve_plot([(norm.ppf(0.95), 3.6, PALE), (1.96, 3.6, BLUE), (-3.6, -1.96, BLUE)], [(-1.96, "-1.96"), (0, "0"), (1.96, "1.96")], "one_or_two_sides.svg", at_t)
print(f"tests at 0.05 of a true hypothesis: {(all_intervals.holds == 'no').sum()} of 10000 reject it")

# Practise on more samples.
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    eggs = rdata.read_rda("data/blue_eggs_data.R")["blue_eggs_data"]["OR.BGC"].dropna()
gifted = pd.read_csv("data/gifted.csv")
samples = {"blue-green chroma of eggs": eggs, "height (cm)": pd.read_csv("data/bdims.csv").hgt, "spending (US$)": pd.read_csv("data/thanksgiving_spend.csv").spending,
           "age at first marriage": pd.read_csv("data/age_at_mar.csv").age, "age at counting to 10 (months)": gifted["count"], "mother's IQ": gifted.motheriq}
plots = [("Blue-green chroma", (0.565, 0.64, 0.005), "blue_eggs"), ("Height (cm)", (145, 200, 5), "adult_heights"), ("Spending (US$)", (0, 300, 20), "spending"),
         ("Age at first marriage", (10, 44, 2), "marriage_age"), ("Age at counting to 10 (months)", (20, 40, 2), "gifted_count"), ("Mother's IQ", (100, 135, 5), "gifted_mother_iq")]
for values, (label, breaks, name) in zip(samples.values(), plots):
    histogram(values, label, steps(*breaks), f"{name}.svg")
practice = pd.DataFrame([{"data": name, "n": len(v), "mean": v.mean(), "sd": v.std(), "standard_error": error(v.std(), len(v)),
                          **{end: interval(name, v.mean(), v.std(), len(v), 0.95)[end] for end in ("lower", "upper")}} for name, v in samples.items()])
for d in practice.to_dict("records"):
    print(f"{d['data']}: n {d['n']}, mean {d['mean']:.4f}, SD {d['sd']:.4f}, standard error {d['standard_error']:.4f}, 95% interval {d['lower']:.4f} to {d['upper']:.4f}")
mothers = test("mother's IQ", gifted.motheriq.mean(), 100, gifted.motheriq.std(), 36, "different")
print(f"mother's IQ against 100: t = {mothers['t']:.2f}")
# Save the results.
# Each row is named by what it is about and its level or side.
intervals = [{**i, "what": f"{i['what']}, {100 * i['level']:.0f}%"} for i in first + levels + [bmi_interval, tuna]]
bounds = [{**b, "what": f"{b['what']}, {b['side']}, {100 * b['level']:.0f}%"} for b in bounds + [asleep]]
tests = [{**r, "what": f"{r['what']}, {r['alternative']}"} for r in wishes + asked + sides + [mothers]]
for table, file in [(settled, "settled.csv"), (spread, "standard_errors.csv"), (shown, "samples_25.csv"), (pd.DataFrame(intervals), "intervals.csv"),
                    (pd.DataFrame(bounds), "bounds.csv"), (pd.DataFrame(tests), "tests.csv"), (practice, "practice.csv")]:
    table.to_csv(file, index=False)
print("saved 7 tables and 22 plots")
