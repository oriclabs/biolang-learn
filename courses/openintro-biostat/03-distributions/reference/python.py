"""The lesson in scipy, pandas and matplotlib, written by us: scipy.stats holds the distributions,
and the plots are matplotlib's own. Run from the lesson's folder, with data/ beside it."""
import itertools
import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED, GREEN, PALE, GREY = "#569BBD", "#F05133", "#4C721D", "#C6DEE9", "#D9D9D9"
binom, norm, poisson, geom, nbinom, hypergeom = stats.binom, stats.norm, stats.poisson, stats.geom, stats.nbinom, stats.hypergeom


def panels(file, plots, rows=1, width=6, height=3.2, **shared):
    """One plot for each function of `plots`, on a grid with this many rows."""
    fig, axes = plt.subplots(rows, len(plots) // rows, figsize=(width, height), layout="constrained", squeeze=False, **shared)
    for ax, plot in zip(axes.flat, plots):
        plot(ax)
    fig.savefig(file)
    plt.close(fig)


def draw(file, plot, width=6, height=3.2, xlabel="", ylabel=""):
    def labelled(ax):
        plot(ax)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
    panels(file, [labelled], width=width, height=height)


def normal_curve(ax, mean=0, sd=1, areas=(), ticks=(), title=""):
    """A normal curve with the areas (low, high, colour) under it filled."""
    x = np.linspace(mean - 3.2 * sd, mean + 3.2 * sd, 201)
    for low, high, colour in areas:
        v = np.linspace(low, high, 201)
        ax.fill_between(v, norm.pdf(v, mean, sd), color=colour, linewidth=0)
    ax.plot(x, norm.pdf(x, mean, sd), color="black", linewidth=1)
    ax.set_yticks([])
    ax.set_xticks(ticks)
    ax.set_title(title, fontsize=10)


def shaded(mean, sd, low, high, ticks, file):
    draw(file, lambda ax: normal_curve(ax, mean, sd, [(low, high, BLUE)], ticks), 4.2, 2.4)


def subtraction(parts, file):
    panels(file, [lambda ax, p=p: normal_curve(ax, areas=[(p[1], p[2], BLUE)], title=p[0]) for p in parts], width=6.4, height=2)


def squares(file, letters, success, xlabel, ylabel, width, height):
    """A square for each letter, coloured by whether it is a success; the first row is at the top."""
    def plot(ax):
        for y, row in enumerate(letters, 1):
            for x, letter in enumerate(row, 1):
                ax.add_patch(plt.Rectangle((x - 0.5, y - 0.5), 1, 1, facecolor=BLUE if letter == success else GREY, edgecolor="white"))
                ax.text(x, y, letter, ha="center", va="center")
        ax.set_xlim(0.5, len(letters[0]) + 0.5)
        ax.set_ylim(len(letters) + 0.5, 0.5)
        ax.set_xticks(range(1, len(letters[0]) + 1))
        ax.set_yticks(range(1, len(letters) + 1))
    draw(file, plot, width, height, xlabel, ylabel)


def columns(x, y, xlabel, ylabel, file, ticks=None):
    def plot(ax):
        ax.bar(x, y, color=BLUE, edgecolor="black", linewidth=0.8)
        ax.set_xticks(x if ticks is None else ticks)
    draw(file, plot, xlabel=xlabel, ylabel=ylabel)

# Count heads in three tosses.
tosses = sorted(itertools.product("TH", repeat=3), key=lambda t: t.count("H"))
heads = pd.DataFrame({"heads": range(4)})
heads["fair"] = [sum(t.count("H") == h for t in tosses) / 8 for h in heads.heads]
heads["unfair"] = binom.pmf(heads.heads, 3, 0.7)
for h in heads.itertuples():
    print(f"{h.heads} heads: {h.fair:.3f} with a fair coin, {h.unfair:.3f} with P(heads) = 0.70")
squares("coin_outcomes.svg", tosses, "H", "Toss", "Outcome", 3.8, 3.6)
columns(heads.heads, heads.fair, "Number of heads", "Probability", "coin_heads.svg")
trial = pd.DataFrame({"responders": range(21)})
trial["probability"] = binom.pmf(trial.responders, 20, 0.2)
print(f"20 patients, response 0.20: P(12 or more respond) {binom.sf(11, 20, 0.2):.6f}")
columns(trial.responders, trial.probability, "Patients who respond", "Probability", "clinical_trial.svg", range(0, 21, 2))

# Find the expected value and the spread.
def expect(values, p):
    return float(np.dot(values, p))
def variance_of(values, p):
    return expect((np.asarray(values) - expect(values, p)) ** 2, p)
print(f"heads in three tosses: E = {expect(heads.heads, heads.fair)}, variance {variance_of(heads.heads, heads.fair)}, SD {math.sqrt(variance_of(heads.heads, heads.fair)):.3f}; unfair coin E = {expect(heads.heads, heads.unfair):.1f}")

# A year costs 12 premiums of 79 dollars, and 20 dollars for each visit.
year = lambda visits: 12 * 79 + 20 * visits
costs = pd.DataFrame({"visits": [1, 3, 4, 8], "probability": [0.3, 0.4, 0.2, 0.1]})
costs["cost"] = year(costs.visits)
costs["weighted"] = costs.cost * costs.probability
mean_cost = costs.weighted.sum()
costs["squared"] = (costs.cost - mean_cost) ** 2 * costs.probability
var_cost = costs.squared.sum()
partner, partner_p = [year(1), year(2)], [0.4, 0.6]
mean_partner, var_partner = expect(partner, partner_p), variance_of(partner, partner_p)
print(f"employee: E = {mean_cost:.2f}, variance {var_cost:.2f}, SD {math.sqrt(var_cost):.2f}; five years {5 * mean_cost:.0f}")
print(f"partner: E = {mean_partner:.2f}, variance {var_partner:.2f}; both, if independent: E = {mean_cost + mean_partner:.2f}, SD {math.sqrt(var_cost + var_partner):.2f}")

# Count successes with the binomial distribution.
print(f"ten trials: proportion of successes {np.mean([0, 1, 1, 1, 1, 0, 1, 1, 0, 0])}; one trial with p = 0.35: mean 0.35, SD {math.sqrt(0.35 * 0.65):.3f}")
print(f"orders of 1 success in 4 trials: {math.comb(4, 1)}; of 3 in 8: {math.comb(8, 3)}")
print(f"of 40 people {40 * 0.35:.0f} are expected to refuse, SD {math.sqrt(40 * 0.35 * 0.65):.2f}")
# Every question of the lesson with its model and answer; later steps add theirs.
questions = []
def ask(model, answers):
    for question, probability in answers.items():
        print(f"{model}, {question}: {probability:.4f}")
        questions.append({"question": question, "model": model, "probability": probability})
ask("binomial", {"1 of 4 people refuses": binom.pmf(1, 4, 0.35), "3 of 8 people refuse": binom.pmf(3, 8, 0.35), "at most 3 of 8 refuse": binom.cdf(3, 8, 0.35),
                 "1 of 5 smokers falls ill": binom.pmf(1, 5, 0.3), "at most 1 of 5 smokers": binom.cdf(1, 5, 0.3), "at least 1 of 5 smokers": 1 - binom.pmf(0, 5, 0.3)})

# Compare scores with the normal distribution.
def uniform(count, seed):
    """A small random number generator (Lehmer's, 1951), the same in every language: numbers between 0 and 1."""
    steps = itertools.accumulate(range(count), lambda s, _: s * 48271 % 2147483647, initial=seed)
    return np.array(list(steps)[1:]) / 2147483647
normals = norm.ppf(uniform(100000, 51))
def simulated(mean, sd):
    def plot(ax):
        ax.hist(mean + sd * normals, bins=mean + sd * np.linspace(-4, 4, 41), density=True, color=PALE, edgecolor="black", linewidth=0.5)
        ticks = mean + sd * np.arange(-4, 5, 2)
        normal_curve(ax, mean, sd, ticks=ticks, title=f"mean {mean}, SD {sd}")
    return plot
panels("two_normals.svg", [simulated(0, 1), simulated(19, 4)], width=7, height=2.8)
def together(ax):
    normal_curve(ax)
    normal_curve(ax, 19, 4, ticks=[0, 10, 20, 30])
draw("normals_together.svg", together, 6, 2.4)

z = lambda x, mean, sd: (x - mean) / sd
print(f"Student A, SAT 1800: Z = {z(1800, 1500, 300):.2f}; Student B, ACT 24: Z = {z(24, 21, 5):.2f}; an ACT score like A's: {21 + z(1800, 1500, 300) * 5:.0f}")
print(f"blood pressure at 30 years: 125 is Z = {z(125, 115, 17.5):.3f}, 140 is Z = {z(140, 115, 17.5):.2f}; at 65 years 140 is Z = {z(140, 136, 40):.2f}")
def exam(name, mean, sd, score, student, ticks):
    def plot(ax):
        normal_curve(ax, mean, sd, ticks=ticks, title=name)
        height = norm.pdf(score, mean, sd)
        ax.plot([score, score], [0, height], color=BLUE, linestyle="--")
        ax.text(score, height, "  " + student, color=BLUE)
    return plot
panels("sat_act.svg", [exam("SAT", 1500, 300, 1800, "Student A", range(600, 2401, 300)), exam("ACT", 21, 5, 24, "Student B", range(6, 37, 5))], rows=2, width=4.6, height=4.4)

# Turn areas into probabilities.
shares = [norm.cdf(i) - norm.cdf(-i) for i in (1, 2, 3)]
print(f"within 1, 2 and 3 SD: {shares[0]:.4f}, {shares[1]:.4f}, {shares[2]:.4f}; beyond 4 SD on either side 1 in {1 / (2 * norm.sf(4)):.0f}")
def rule(ax):
    normal_curve(ax, areas=[(-3, 3, "#F4DC00"), (-2, 2, GREEN), (-1, 1, BLUE)], ticks=range(-3, 4))
    for i, y, text in [(3, 0.02, "99.7%"), (2, 0.12, "95%"), (1, 0.22, "68%")]:
        ax.plot([-i, i], [y, y], color="black", linewidth=1)
        ax.text(0, y + 0.005, text, ha="center", va="bottom")
draw("empirical_rule.svg", rule, 6, 3.4, "Standard deviations from the mean")

def tail(end, title):
    def plot(ax):
        normal_curve(ax, areas=[(-3.2, end, BLUE)], title=title)
        ax.axvline(0, color="black", linestyle=":", linewidth=1)
    return plot
panels("normal_tails.svg", [tail(-0.8, "negative Z"), tail(0.8, "positive Z")], width=5.6, height=2)
shaded(1500, 300, 540, 1800, range(600, 2401, 300), "sat_below_1800.svg")
shaded(1500, 300, 1630, 2460, [1630], "sat_above_1630.svg")
subtraction([("1", -3.2, 3.2), ("\u2212 0.6676", -3.2, z(1630, 1500, 300)), ("= 0.3324", z(1630, 1500, 300), 3.2)], "subtract_tail.svg")
shaded(70, 3.3, 69, 74, [69, 74], "heights_69_to_74.svg")
subtraction([("0.8873", -3.2, z(74, 70, 3.3)), ("\u2212 0.3809", -3.2, z(69, 70, 3.3)), ("= 0.5063", z(69, 70, 3.3), z(74, 70, 3.3))], "subtract_two.svg")
shaded(70, 3.3, 70 - 3.2 * 3.3, norm.ppf(0.4, 70, 3.3), [70], "height_40th.svg")

ask("normal", {"a Z-score below 0.43": norm.cdf(0.43), "SAT below 1800": norm.cdf(1800, 1500, 300), "SAT of 1630 or more": norm.sf(1630, 1500, 300), "over 60, blood pressure of 140 or more": norm.sf(140, 136, 40),
               "man of 69 to 74 inches": norm.cdf(74, 70, 3.3) - norm.cdf(69, 70, 3.3), "over 60, blood pressure of 130 to 145": norm.cdf(145, 136, 40) - norm.cdf(130, 136, 40)})
percentiles = pd.DataFrame([{"what": f"{what}, percentile {p * 100:.1f}", "z": norm.ppf(p), "value": norm.ppf(p, mean, sd)} for what, p, mean, sd in
                            [("Z", 0.8, 0, 1), ("height of a man (in)", 0.4, 70, 3.3), ("SAT score", 0.95, 1500, 300), ("height of a man (in)", 0.975, 70, 3.3)]])
for p in percentiles.itertuples():
    print(f"{p.what}: Z = {p.z:.3f}, value {p.value:.2f}")

# Approximate a binomial with a normal.
def outline(n, low, high):
    def plot(ax):
        ax.stairs(binom.pmf(range(low, high + 1), n, 0.1), np.arange(low, high + 2) - 0.5, color=BLUE)
        ax.set_yticks([])
        ax.set_title(f"n = {n}", fontsize=10)
    return plot
panels("four_binomials.svg", [outline(10, 0, 6), outline(30, 0, 10), outline(100, 0, 22), outline(300, 10, 50)], rows=2, width=6, height=4.4)
near = norm(80, 8)
approximation = pd.DataFrame({"smokers": ["59 or fewer", "69 to 71"], "exact": [binom.cdf(59, 400, 0.2), binom.pmf([69, 70, 71], 400, 0.2).sum()],
                              "normal": [near.cdf(59), near.cdf(71) - near.cdf(69)], "corrected": [near.cdf(59.5), near.cdf(71.5) - near.cdf(68.5)]})
for a in approximation.itertuples():
    print(f"{a.smokers} smokers of 400: exactly {a.exact:.4f}, normal {a.normal:.4f}, with a correction of 0.5 {a.corrected:.4f}")
def continuity(ax):
    normal_curve(ax, 80, 8, [(69, 71, BLUE)], range(60, 101, 10))
    ax.stairs(binom.pmf([69, 70, 71], 400, 0.2), [68.5, 69.5, 70.5, 71.5], color=RED, linewidth=1.5)
draw("continuity.svg", continuity, 6, 3, "Smokers among 400")

# Check whether data are normal.
def numbers(file, name):
    """The numbers of `name <- c(1, 2, ...)` in one of the book's R files, read as text."""
    inside = re.search(rf"{name} <- c\((.*?)\)", Path("data", file).read_text(), re.S)[1]
    return np.array([float(v) for v in inside.split(",")])

def quantiles(values):
    """Where each value would lie if the data were normal, with the plotting positions of R's qqnorm."""
    n = len(values)
    shift = 3 / 8 if n <= 10 else 1 / 2
    return norm.ppf((np.arange(1, n + 1) - shift) / (n + 1 - 2 * shift)), np.sort(values)
def qq(values, ylabel, title=""):
    def plot(ax):
        x, y = quantiles(values)
        low, high = np.quantile(values, [0.25, 0.75])
        slope = (high - low) / (2 * norm.ppf(0.75))
        ends = np.array([x[0], x[-1]])
        ax.scatter(x, y, s=14, color=BLUE)
        ax.plot(ends, low + slope * (ends + norm.ppf(0.75)), color="black", linewidth=1)
        ax.set_xlabel("Theoretical quantiles")
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=10)
    return plot
def fitted(values, bins, xlabel, title=""):
    def plot(ax):
        ax.hist(values, bins=bins, density=True, color=BLUE, edgecolor="black", linewidth=0.8)
        x = np.linspace(bins[0], bins[-1], 201)
        ax.plot(x, norm.pdf(x, np.mean(values), np.std(values, ddof=1)), color="black", linewidth=1)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Density")
        ax.set_title(title, fontsize=10)
    return plot
def both(values, bins, label, name):
    panels(f"{name}_hist.svg", [fitted(values, bins, label)], width=4.2, height=3.4)
    panels(f"{name}_qq.svg", [qq(values, label)], width=4.2, height=3.4)

men = numbers("fcidMHeights-data.R", "obs") / 2.54
both(men, np.arange(59.5, 80, 2), "Male heights (in)", "male_heights")
samples = {name: numbers("normalExamples-data.R", key) for name, key in [("n = 40", "obs1"), ("n = 100", "obs2"), ("n = 400", "obs3")]}
panels("normal_samples_hist.svg", [fitted(v, np.arange(-3.5, 3.6, 0.5), "", n) for n, v in samples.items()], width=7.2, height=2.8, sharey=True)
panels("normal_samples_qq.svg", [qq(v, "Observed", n) for n, v in samples.items()], width=7.2, height=2.8)
nba = pd.read_csv("data/nba_heights.csv").h_in
both(nba, np.arange(68.5, 91), "Height (in)", "nba")
poker = numbers("pokerNormal.R", "obs")
both(poker, np.arange(-2000, 4001, 500), "Poker earnings (US$)", "poker")
four = {f"Data {i}": numbers("normalQuantileExer-data.R", f"obs{i}") for i in range(1, 5)}
panels("four_qq.svg", [qq(v, "Observed", n) for n, v in four.items()], rows=2, width=6, height=5.2)
skewed = {"First": 0.3 * stats.chi2.ppf(uniform(25, 7), 1.4), "Second": 16 - 2 * np.exp(0.8 * norm.ppf(uniform(50, 11)))}
panels("skewed_qq.svg", [qq(v, "Observed", n) for n, v in skewed.items()], width=6.4, height=3)
scores = np.array([79, 83, 57, 82, 94, 83, 72, 74, 73, 71, 66, 89, 78, 81, 78, 81, 88, 69, 77, 79])
both(scores, np.arange(50, 101, 5), "Scores", "scores")
women = np.array([54, 55, 56, 56, 57, 58, 58, 59, 60, 60, 60, 61, 61, 62, 62, 63, 63, 63, 64, 65, 65, 67, 67, 69, 73])
both(women, np.arange(47.5, 78, 5), "Heights (in)", "female_heights")

sets = {"men": men, **samples, "NBA players": nba, "poker": poker, **four, "exam scores": scores, "women students": women}
checked = pd.DataFrame([{"data": name, "n": len(v), "mean": np.mean(v), "sd": np.std(v, ddof=1), "within": np.mean(np.abs(v - np.mean(v)) <= np.std(v, ddof=1)),
                         "straightness": np.corrcoef(*quantiles(v))[0, 1]} for name, v in sets.items()])
for d in checked.itertuples():
    print(f"{d.data}: n {d.n}, mean {d.mean:.2f}, SD {d.sd:.2f}, within 1 SD {d.within:.2f}, correlation in the plot {d.straightness:.3f}")

# Count rare events with the Poisson distribution.
days = poisson.ppf(uniform(365, 51), 4.4).astype(int)
print(f"365 simulated days: {days.sum()} heart attacks, mean {days.mean():.2f}, SD {days.std(ddof=1):.2f}; the model's SD {math.sqrt(4.4):.2f}")
counted = pd.DataFrame({"events": range(days.max() + 1), "days": np.bincount(days)})
counted["expected"] = 365 * poisson.pmf(counted.events, 4.4)
columns(counted.events, counted.days, "Heart attacks in a day", "Days", "heart_attacks.svg")
week = 4.4 * 7
print(f"exactly 2 in a week {poisson.pmf(2, week):.2e}, at most 2 {poisson.cdf(2, week):.2e}")
print(f"leukemia in five years: {319055000 * 0.2 * 30 / 1e6 * 5:.1f} cases expected")
ask("Poisson", {"4 heart attacks in a day": poisson.pmf(4, 4.4), "at least 3 heart attacks in a week": poisson.sf(2, week)})

# Wait for a success.
# scipy's geometric distribution counts all the trials, as the book does; its negative binomial counts the failures.
first = pd.DataFrame({"trial": range(1, 15)})
first["probability"] = geom.pmf(first.trial, 0.35)
columns(first.trial, first.probability, "Number of trials", "Probability", "first_success.svg")
print(f"trials until the first refusal: mean {geom.mean(0.35):.2f}, SD {geom.std(0.35):.2f}")
places = list(itertools.combinations(range(5), 2))
print(f"orders with the 4th success at attempt 6: {len(places)}, each with probability {0.2 ** 2 * 0.8 ** 4:.4f}")
squares("extraction_orders.svg", ["".join("F" if i in failed else "S" for i in range(6)) for failed in reversed(places)], "S", "Extraction attempt", "Order", 4.2, 4)
ask("geometric", {"first refusal at person 1": geom.pmf(1, 0.35), "first refusal at person 2": geom.pmf(2, 0.35), "first refusal at person 3": geom.pmf(3, 0.35), "first refusal within 4 people": geom.cdf(4, 0.35)})
ask("negative binomial", {"4th extraction at attempt 6": nbinom.pmf(2, 4, 0.8), "4th extraction at attempt 5": nbinom.pmf(1, 4, 0.8), "4th extraction within 5 attempts": nbinom.cdf(1, 4, 0.8)})
ask("binomial", {"heart attacks on 3 of 7 days": binom.pmf(3, 7, 0.7)})
ask("negative binomial", {"2nd day with one is day 4": nbinom.pmf(2, 2, 0.7)})
ask("geometric", {"first day with one is day 5": geom.pmf(5, 0.7)})

# Sample without replacement.
print(f"50 deer are marked, and 5 of 40 caught later are: about {50 / (5 / 40):.0f} deer")
ways = {k: math.comb(4, k) * math.comb(5, 3 - k) for k in (3, 2, 1, 0)}
print(f"samples of 3 out of 9 deer with 3, 2, 1 and 0 marked: {' + '.join(map(str, ways.values()))} = {math.comb(9, 3)}")
def deer(ax):
    for marked, count in ways.items():
        ax.scatter([1, 2, 3], [marked] * 3, s=260, color=[BLUE if i <= marked else GREY for i in (1, 2, 3)])
        ax.text(4.4, marked, f"{count} ways", ha="center", va="center")
    ax.set_xlim(0.4, 5.4)
    ax.set_ylim(-0.5, 3.5)
    ax.set_xticks([])
    ax.set_yticks(range(4))
draw("deer_samples.svg", deer, 4.6, 3.2, ylabel="Marked deer in the sample")
# scipy's order: everyone, those marked, those drawn.
ask("hypergeometric", {"1 marked deer in 3, not put back": hypergeom.pmf(1, 9, 4, 3)})
ask("binomial", {"1 marked deer in 3, put back": binom.pmf(1, 3, 4 / 9)})
ask("hypergeometric", {"6 smokers among 10 patients": hypergeom.pmf(6, 120, 30, 10), "at least 2 smokers among 10": hypergeom.sf(1, 120, 30, 10)})

# Study two variables together.
both_costs = np.array([[0.18, 0.12], [0.15, 0.25], [0.04, 0.16], [0.03, 0.07]])
total = both_costs.sum(axis=1)
joint = pd.DataFrame({"employee": costs.cost, "partner_968": both_costs[:, 0], "partner_988": both_costs[:, 1], "total": total, "given_968": both_costs[:, 0] / total, "given_988": both_costs[:, 1] / total})
for j in joint.itertuples():
    print(f"employee {j.employee}: total {j.total:.2f}; then the partner pays 968 with {j.given_968:.3f}, 988 with {j.given_988:.3f}")
print(f"partner: 968 with {joint.partner_968.sum():.2f}, 988 with {joint.partner_988.sum():.2f}")
def related(xs, ys, p):
    """The correlation of two variables from the table of their joint probabilities."""
    p = np.asarray(p)
    px, py = p.sum(axis=1), p.sum(axis=0)
    covariance = np.sum(p * np.outer(np.asarray(xs) - expect(xs, px), np.asarray(ys) - expect(ys, py)))
    vx, vy = variance_of(xs, px), variance_of(ys, py)
    return covariance / math.sqrt(vx * vy), math.sqrt(vx + vy + 2 * covariance), math.sqrt(vx + vy - 2 * covariance), math.sqrt(vx + vy)
correlation, sd_sum, _, sd_independent = related(costs.cost, partner, both_costs)
print(f"couple: correlation {correlation:.3f}, SD of the sum {sd_sum:.2f}, and {sd_independent:.2f} if independent")
correlation, _, sd_difference, _ = related([1, 4], [1, 2], [[0.2, 0.4], [0.3, 0.1]])
print(f"practice table: P(X = 1 | Y = 2) {0.4 / 0.5:.2f}, correlation {correlation:.3f}, SD of X - Y {sd_difference:.2f}")
print(f"MCAT: SD of the total {math.sqrt(3 * 3.0 ** 2 + 3.1 ** 2):.2f} if the parts were independent, 10.6 in fact")
# Save the results.
for table, file in [(heads, "heads.csv"), (trial, "trial.csv"), (costs, "costs.csv"), (pd.DataFrame(questions), "questions.csv"), (percentiles, "percentiles.csv"), (approximation, "approximation.csv"),
                    (checked, "datasets.csv"), (counted, "days.csv"), (first, "waiting.csv"), (joint, "joint.csv")]:
    table.to_csv(file, index=False)
print("saved 10 tables and 34 plots")
