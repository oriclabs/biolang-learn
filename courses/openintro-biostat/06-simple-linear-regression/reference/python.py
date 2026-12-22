"""The lesson in numpy, scipy, pandas and matplotlib, written by us: the same lines, tables and
plots, with matplotlib's own look. Run from the lesson's folder, with data/ beside it."""
import math

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy import stats
from scipy.stats import norm

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED = "#569BBD", "#F05133"


def draw(file, plot, xlabel="", ylabel="", width=6, height=3.4):
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    plot(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)


def cloud(ax, x, y, alpha=0.5, size=30):
    ax.scatter(x, y, color=BLUE, alpha=alpha, s=size, linewidths=0)


def scatter(x, y, xlabel, ylabel, file, line=None, width=6, height=3.4, **settings):
    """Points, and a line with its intercept and slope."""
    def plot(ax):
        cloud(ax, x, y)
        if line is not None:
            ax.axline((0, line[0]), slope=line[1], color=RED)
            ax.set_xlim(np.min(x) - np.ptp(x) * 0.04, np.max(x) + np.ptp(x) * 0.04)
            ax.set_ylim(np.min(y) - np.ptp(y) * 0.06, np.max(y) + np.ptp(y) * 0.06)
        ax.set(**settings)
    draw(file, plot, xlabel, ylabel, width, height)


def panels(sets, columns, file, width=7, height=3):
    """Several plots in one figure. Each panel is a function that draws one of them."""
    fig, axes = plt.subplots(math.ceil(len(sets) / columns), columns, figsize=(width, height), layout="constrained")
    for ax, panel in zip(np.ravel(axes), sets):
        panel(ax)
    fig.savefig(file)
    plt.close(fig)


def dots(title, x, y, line=None, dashed=None):
    def panel(ax):
        cloud(ax, x, y, size=14)
        if line is not None:
            ends = np.array([np.min(x), np.max(x)])
            ax.plot(ends, line[0] + line[1] * ends, color="black", linewidth=1)
        if dashed is not None:
            ax.axhline(dashed, color="black", linestyle="--", linewidth=1)
        ax.set_title(title, fontsize=10)
    return panel


def right_closed(values, breaks):
    """R's bins hold their right edge and numpy's their left: a value on an edge moves just below it."""
    values = np.asarray(values, dtype=float)
    return np.where(np.isin(values, breaks[1:]), np.nextafter(values, -np.inf), values)


def histogram(title, values, low, step, count, density=False):
    def panel(ax):
        breaks = low + step * np.arange(count + 1)
        ax.hist(right_closed(values, breaks), bins=breaks, density=density, color=BLUE, edgecolor="black")
        if density:
            x = np.linspace(breaks[0], breaks[-1], 101)
            ax.plot(x, norm.pdf(x, 0, np.std(values, ddof=1)), color="black", linewidth=1)
        ax.set_title(title, fontsize=10)
    return panel


def bars(values, low, step, count):
    """A histogram with the normal curve of the same SD."""
    return histogram("Histogram of the residuals", values, low, step, count, True)


def quantiles(values):
    """A normal probability plot, with the line through the quartiles."""
    ordered = np.sort(values)
    low, high = np.quantile(ordered, [0.25, 0.75])
    slope = (high - low) / (2 * norm.ppf(0.75))
    return dots("Normal probability plot", norm.ppf((np.arange(len(ordered)) + 0.5) / len(ordered)), ordered, (low + slope * norm.ppf(0.75), slope))


def uniform(count, seed):
    """Random numbers between 0 and 1 that every language can repeat."""
    state, found = seed * 1000003, []
    for _ in range(count):
        state = state * 48271 % 2147483647
        found.append(state / 2147483647)
    return np.array(found)


def noise(count, seed):
    return norm.ppf(uniform(count, seed))

# Draw the points first.
frog = pd.read_csv("data/frog.csv")
scatter(frog["body.size"], frog["clutch.volume"], "Body size (cm)", "Clutch volume (mm³)", "frog_clutch.svg")
prevend = pd.read_csv("data/prevend.samp.csv")
scatter(prevend.Age, prevend.RFFT, "Age (years)", "RFFT score", "rfft_age.svg")

# Fit the line with the smallest squares.
class Fit:
    """The least squares line of one column by another, with its residuals and the test of its slope."""
    def __init__(self, what, rows, x, y):
        known = pd.DataFrame(rows)[[x, y]].dropna()
        self.what, self.x, self.y = what, known[x].to_numpy(float), known[y].to_numpy(float)
        model = stats.linregress(self.x, self.y)
        n = len(known)
        margin = stats.t.ppf(0.975, n - 2) * model.stderr
        self.line = (model.intercept, model.slope)
        self.predicted = model.intercept + model.slope * self.x
        self.residuals = self.y - self.predicted
        self.row = {"what": what, "n": n, "intercept": model.intercept, "slope": model.slope, "r": model.rvalue, "r_squared": model.rvalue**2, "residual_sd": math.sqrt(np.sum(self.residuals**2) / (n - 2)),
            "se_intercept": model.intercept_stderr, "se_slope": model.stderr, "t": model.slope / model.stderr, "df": n - 2, "p": model.pvalue, "lower": model.slope - margin, "upper": model.slope + margin}
def tell(f):
    r = f.row
    print(f"{f.what}: {r['intercept']:.4f} {'-' if r['slope'] < 0 else '+'} {abs(r['slope']):.4f} x, r = {r['r']:.3f}, R2 = {r['r_squared']:.3f}, n {r['n']}")
rfft = Fit("RFFT score by age", prevend, "Age", "RFFT")
tell(rfft)
print(f"from the summary: slope {np.std(rfft.y, ddof=1) / np.std(rfft.x, ddof=1) * rfft.row['r']:.2f}, intercept {np.mean(rfft.y) - rfft.row['slope'] * np.mean(rfft.x):.2f}")
# Three people, and how far they are from the line.
marked = [499, 169, 217]
for i in marked:
    print(f"age {rfft.x[i]:.0f}: score {rfft.y[i]:.0f}, predicted {rfft.predicted[i]:.2f}, residual {rfft.residuals[i]:.2f}")
def marks(ax, x, y):
    for i, shape in zip(marked, ["+", (8, 2), "^"]):
        ax.scatter(x[i], y[i], marker=shape, s=70, linewidths=1.5, zorder=3, **({"facecolors": "none", "edgecolors": RED} if shape == "^" else {"color": RED}))
def rfft_line(ax):
    cloud(ax, rfft.x, rfft.y)
    ends = np.array([36, 81])
    ax.plot(ends, rfft.line[0] + rfft.line[1] * ends, color="black")
    ax.vlines(rfft.x[marked], rfft.predicted[marked], rfft.y[marked], color=RED, linestyle=":")
    marks(ax, rfft.x, rfft.y)
draw("rfft_line.svg", rfft_line, "Age (years)", "RFFT score")
nhanes = pd.read_csv("data/nhanes.samp.adult.500.csv")
weight = Fit("weight by height (kg, cm)", nhanes, "Height", "Weight")
tell(weight)
scatter(weight.x, weight.y, "Height (cm)", "Weight (kg)", "weight_height.svg", weight.line)
tall = weight.line[0] + weight.line[1] * 71 / 0.3937
print(f"5 feet 11 inches: {tall:.2f} kg or {tall / 0.454:.1f} lb")

# Look at what the line leaves over.
def later(count, seed):
    return noise(2 * count, seed)[count:]
# The first half of the random numbers gives x, the second half the distance from the line.
u, v, w = uniform(25, 1), 4 * uniform(30, 2), uniform(40, 3)
made = [Fit(what, {"x": x, "y": y}, "x", "y") for what, x, y in [("Straight", u, -8 * u + later(25, 1)), ("Curved", v, -2 * v**2 + later(30, 2)), ("Wider to the right", w, 0.2 * w + (0.1 + w) * later(40, 3))]]
panels([dots(f.what, f.x, f.y, f.line) for f in made] + [dots(f.what + ": residuals", f.predicted, f.residuals, dashed=0) for f in made], 3, "line_shapes.svg", 7.2, 4.4)
def residual_plot(f, xlabel, file, extra=None):
    def plot(ax):
        cloud(ax, f.predicted, f.residuals)
        ax.axhline(0, color="black", linestyle="--", linewidth=1)
        if extra:
            extra(ax, f.predicted, f.residuals)
    draw(file, plot, xlabel, "Residual")
residual_plot(rfft, "Predicted RFFT score", "rfft_residuals.svg", marks)
residual_plot(weight, "Predicted weight (kg)", "weight_residuals.svg")

# Check that the residuals are normal.
def normal_check(f, low, step, count, file):
    panels([bars(f.residuals, low, step, count), quantiles(f.residuals)], 2, file)
normal_check(rfft, -70, 10, 13, "rfft_normal.svg")
normal_check(weight, -40, 20, 9, "weight_normal.svg")

# Measure how much the line explains.
def share(f):
    print(f"{f.what}: variance {np.var(f.y, ddof=1):.2f}, of the residuals {np.var(f.residuals, ddof=1):.2f}, explained {1 - np.var(f.residuals) / np.var(f.y):.3f}")
share(rfft)
share(weight)

# Put two groups on a line.
world = pd.read_csv("data/wdi.2011.csv").assign(log_mortality=lambda t: np.log(t["inf.mort"]))
panels([histogram("Deaths per 1,000 births", world["inf.mort"], 0, 10, 11), histogram("Logarithm", world.log_mortality, 0.5, 0.5, 9)], 2, "mortality_hists.svg")
sanitation = Fit("log infant mortality by good sanitation", world, "sanit.access.num", "log_mortality")
tell(sanitation)
print(f"infant mortality: {math.exp(sanitation.line[0]):.2f} with poor sanitation, {math.exp(sum(sanitation.line)):.2f} with good, ratio {math.exp(sanitation.line[1]):.3f}")
scatter(sanitation.x, sanitation.y, "Access to sanitation (0 low, 1 high)", "Log infant mortality", "sanitation.svg", sanitation.line, 4.8, 4, xlim=(-0.5, 1.5), xticks=[0, 1])
residual_plot(sanitation, "Predicted log infant mortality", "sanitation_residuals.svg")
normal_check(sanitation, -2, 0.5, 9, "sanitation_normal.svg")

# Watch for a point that turns the line.
states = pd.read_csv("data/census.2010.csv")
capital = states.state == "District of Columbia"
with_dc = Fit("infant mortality by doctors, with DC", states, "doctors", "inf.mort")
without_dc = Fit("infant mortality by doctors, 50 states", states[~capital], "doctors", "inf.mort")
tell(with_dc)
tell(without_dc)
def doctors_dc(ax):
    cloud(ax, without_dc.x, without_dc.y)
    ax.scatter(states.doctors[capital], states["inf.mort"][capital], color=RED, s=30)
    ends = np.array([150, 825])
    ax.plot(ends, with_dc.line[0] + with_dc.line[1] * ends, color=RED)
labels = ("Doctors per 100,000 people", "Infant mortality per 1,000")
draw("doctors_dc.svg", doctors_dc, *labels)
scatter(without_dc.x, without_dc.y, *labels, "doctors_states.svg", without_dc.line)
residual_plot(without_dc, "Predicted infant mortality", "doctors_residuals.svg")
normal_check(without_dc, -3, 1, 7, "doctors_normal.svg")

# Test the slope.
def tell_slope(f):
    r = f.row
    print(f"{f.what}: slope {r['slope']:.4f}, standard error {r['se_slope']:.4f}, t = {r['t']:.2f}, df {r['df']}, p = {r['p']:.2e}, 95% {r['lower']:.4f} to {r['upper']:.4f}")
tell_slope(without_dc)
tell_slope(rfft)

# Find the t-test inside the line.
low, high = [sanitation.y[sanitation.x == g] for g in (0, 1)]
def as_row(what, test):
    difference = np.mean(high) - np.mean(low)
    return {"what": what, "difference": difference, "standard_error": difference / test.statistic, "t": test.statistic, "df": test.df, "p": test.pvalue}
r = sanitation.row
same = [{"what": "slope of the line", "difference": r["slope"], "standard_error": r["se_slope"], "t": r["t"], "df": r["df"], "p": r["p"]}, as_row("t-test, pooled SD", stats.ttest_ind(high, low)), as_row("t-test, Welch", stats.ttest_ind(high, low, equal_var=False))]
for s in same:
    print(f"{s['what']}: {s['difference']:.4f}, standard error {s['standard_error']:.4f}, t = {s['t']:.2f}, df {s['df']:.2f}, p = {s['p']:.2e}")

# Predict an average and a new person.
def at(f, what, value):
    """At one value of x: the interval for the mean of y there, and the wider one for a new observation."""
    predicted = f.line[0] + f.line[1] * value
    share = 1 / f.row["n"] + (value - np.mean(f.x)) ** 2 / np.sum((f.x - np.mean(f.x)) ** 2)
    se_mean = f.row["residual_sd"] * np.sqrt(share)
    se_new = f.row["residual_sd"] * np.sqrt(1 + share)
    critical = stats.t.ppf(0.975, f.row["df"])
    return {"what": what, "at": value, "predicted": predicted, "se_mean": se_mean, "mean_lower": predicted - critical * se_mean, "mean_upper": predicted + critical * se_mean, "se_new": se_new, "new_lower": predicted - critical * se_new, "new_upper": predicted + critical * se_new}
def tell_at(r):
    print(f"{r['what']}: {r['predicted']:.2f}, mean {r['mean_lower']:.2f} to {r['mean_upper']:.2f}, new {r['new_lower']:.2f} to {r['new_upper']:.2f}")
sixty = at(rfft, "RFFT score at age 60", 60)
tell_at(sixty)
band = at(rfft, "band", np.linspace(36, 81, 91))
def rfft_intervals(ax):
    cloud(ax, rfft.x, rfft.y, 0.25)
    ax.plot(band["at"], band["predicted"], color=BLUE, linewidth=2)
    for side in ["lower", "upper"]:
        ax.plot(band["at"], band["mean_" + side], color=RED)
        ax.plot(band["at"], band["new_" + side], color=RED, linestyle="--")
draw("rfft_intervals.svg", rfft_intervals, "Age (years)", "RFFT score")

# Practise on judging a plot.
letters6 = ["(a)", "(b)", "(c)", "(d)", "(e)", "(f)"]
def six(x, curves, seed, file):
    """Six clouds of points: a curve for each, and how far the points are from it."""
    panels([dots(letters6[i], x, curve + spread * noise(len(x), seed + i)) for i, (curve, spread) in enumerate(curves)], 3, file, 7.2, 4.4)
x = np.arange(121) * 0.05
six(x, [((x - 3) ** 2 - 4, 1), (3 * x + 10, 2), (3 * x + 10, 20), (1 - (x - 3) ** 2, 2), (-5 * x, 2), (0 * x, 1)], 11, "shapes_1.svg")
x = -3 + np.arange(141) * 0.05
six(x, [(-0.5 * x**3 + x**2 + x, 2), (2 * x**4 - 0.5 * x**3 + x**2 + x, 30), (3 * x, 2), (3 * x, 20), (-3 * x, 10), (-3 * x, 5)], 21, "shapes_2.svg")
# Two lines to imagine the residuals of, and two sets of residuals to judge.
def simulated(x, y):
    return Fit("simulated", {"x": x, "y": y}, "x", "y")
hundred = np.arange(1, 101)
guess = [simulated(hundred, 3 * hundred + 5 + 20 * noise(100, 31)), simulated(hundred, 4 * hundred + 5 + (101 - hundred) * noise(100, 32))]
panels([dots(letters6[i], f.x, f.y, f.line) for i, f in enumerate(guess)], 2, "guess_residuals.svg")
many = np.arange(1, 301)
trends = [simulated(many, many + many * noise(300, 33)), simulated(many, np.log(many) + 0.5 * noise(300, 34))]
panels([dots(letters6[i], f.x, f.residuals, dashed=0) for i, f in enumerate(trends)], 2, "residual_trends.svg", 7, 2.6)
# One point changed in each plot: its place in the list, its x, and its y.
fifty = np.arange(1, 51)
def outliers(y, changes, file):
    lines = []
    for place, new_x, new_y in changes:
        x, changed, rest = fifty.copy(), y.copy(), fifty != place
        x[place - 1], changed[place - 1] = new_x, new_y
        lines.append(simulated(x, changed))
        print(f"{file}: slope {lines[-1].row['slope']:.2f} with the point, {simulated(x[rest], changed[rest]).row['slope']:.2f} without")
    panels([dots(letters6[i], f.x, f.y, f.line) for i, f in enumerate(lines)], 3, file + ".svg", 7.2, 2.8)
falling = -2 * fifty + 20 + 10 * noise(50, 41)
outliers(falling, [(50, 200, falling[49]), (50, 200, -370), (26, 26, falling[25] + 100)], "outliers_1")
rising = 3 * fifty + 3 + 10 * noise(50, 41)
outliers(rising, [(50, -50, rising[49]), (50, -50, -300), (26, 26, rising[25] + 100)], "outliers_2")

# Practise on fitting a line.
body = pd.read_csv("data/bdims.csv")
shoulders = Fit("height by shoulder girth (cm)", body, "sho_gi", "hgt")
hips = Fit("weight by hip girth (kg, cm)", body, "hip_gi", "wgt")
scatter(shoulders.x, shoulders.y, "Shoulder girth (cm)", "Height (cm)", "shoulder_height.svg")
scatter(hips.x, hips.y, "Hip girth (cm)", "Weight (kg)", "hip_weight.svg")
murders = Fit("murders per million by poverty (%)", pd.read_csv("data/murders.csv"), "perc_pov", "annual_murders_per_mil")
scatter(murders.x, murders.y, "Percent in poverty", "Annual murders per million", "murders.svg", murders.line)
cats = Fit("heart weight of cats by body weight (g, kg)", pd.read_csv("data/cats.csv"), "Bwt", "Hwt")
scatter(cats.x, cats.y, "Body weight (kg)", "Heart weight (g)", "cats.svg", cats.line)
fish = rdata.read_rda("data/orange_guppies.Rdata")["orange.guppies"].assign(relative_orange=lambda t: t["orange.area"] / (t.length * t.height))
lengths = Fit("length of guppies by height", fish, "height", "length")
scatter(lengths.x, lengths.y, "Height", "Length", "guppies.svg", lengths.line)
panels([dots("Residuals by height", lengths.x, lengths.residuals, dashed=0), quantiles(lengths.residuals)], 2, "guppies_checks.svg")
menu = pd.read_csv("data/starbucks.csv")
carbs = Fit("carbohydrates by calories (g)", menu, "calories", "carb")
panels([dots("Carbs (g) by calories", carbs.x, carbs.y, carbs.line), dots("Residuals by calories", carbs.x, carbs.residuals, dashed=0), bars(carbs.residuals, -40, 10, 7)], 3, "starbucks_carbs.svg", 7.8, 2.8)
protein = Fit("protein by calories (g)", menu, "calories", "protein")
panels([dots("Protein (g) by calories", protein.x, protein.y, protein.line), dots("Residuals by calories", protein.x, protein.residuals, dashed=0)], 2, "starbucks_protein.svg")
lunches = Fit("helmets by reduced-fee lunches (%)", pd.read_csv("data/helmet.csv"), "lunch", "helmet")
scatter(lunches.x, lunches.y, "Children with a reduced-fee lunch (%)", "Bike riders with a helmet (%)", "helmets.svg", lunches.line)
practice = [shoulders, hips, murders, cats, lengths, carbs, protein, lunches]
for f in practice:
    tell(f)

# Practise on tests and predictions.
colour = Fit("orange area of guppies by heterozygosity", fish, "MLH", "relative_orange")
panels([dots("Orange area by heterozygosity", colour.x, colour.y, colour.line), dots("Residuals by heterozygosity", colour.x, colour.residuals, dashed=0), quantiles(colour.residuals)], 3, "guppies_orange.svg", 7.8, 2.8)
sizes = Fit("weight by height, active people (kg, cm)", body, "hgt", "wgt")
scatter(sizes.x, sizes.y, "Height (cm)", "Weight (kg)", "active_people.svg", sizes.line)
beer = Fit("blood alcohol by cans of beer", pd.read_csv("data/bac.csv"), "beers", "bac")
scatter(beer.x, beer.y, "Cans of beer", "Blood alcohol (g/dL)", "beer.svg", beer.line)
# The couples whose ages are both known, with heights in inches.
couples = pd.read_csv("data/husbands_wives.csv").dropna(subset=["age_wife"]).assign(husband_in=lambda t: t.ht_husband / 25.4, wife_in=lambda t: t.ht_wife / 25.4)
heights = Fit("wife's height by husband's (in)", couples, "husband_in", "wife_in")
scatter(heights.x, heights.y, "Husband's height (in)", "Wife's height (in)", "couples_height.svg", heights.line)
ages_of = Fit("wife's age by husband's", couples, "age_husband", "age_wife")
scatter(ages_of.x, ages_of.y, "Husband's age (years)", "Wife's age (years)", "couples_age.svg", ages_of.line)
tests = [colour, sizes, beer, heights, ages_of]
for f in tests:
    tell_slope(f)
steady = (ages_of.row["slope"] - 1) / ages_of.row["se_slope"]
print(f"is the slope of the ages 1? t = {steady:.2f}, p = {2 * stats.t.cdf(-abs(steady), 168):.5f}")
predictions = [sixty, at(shoulders, "height for a shoulder girth of 100 cm", 100), at(lengths, "length of a guppy of height 180", 180), at(ages_of, "age of the wife of a man of 55", 55)]
for p in predictions[1:]:
    tell_at(p)

every = pd.DataFrame([f.row for f in [rfft, weight, sanitation, with_dc, without_dc] + practice + tests])
every[["what", "n", "intercept", "slope", "r", "r_squared", "residual_sd"]].to_csv("lines.csv", index=False)
every[["what", "slope", "se_intercept", "se_slope", "t", "df", "p", "lower", "upper"]].to_csv("slopes.csv", index=False)
pd.DataFrame(same).to_csv("same_test.csv", index=False)
pd.DataFrame(predictions).to_csv("predictions.csv", index=False)
