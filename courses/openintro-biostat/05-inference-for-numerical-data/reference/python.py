"""The lesson in numpy, scipy, pandas and matplotlib, written by us: the same tests, tables and
plots, with matplotlib's own look. Run from the lesson's folder, with data/ beside it."""
import itertools
import math

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import NullFormatter, NullLocator
from scipy import stats
from scipy.optimize import brentq
from scipy.stats import norm

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED, PALE, GREEN = "#569BBD", "#F05133", "#C6DEE9", "#4C721D"


def draw(file, plot, width=6, height=3.4, xlabel="", ylabel=""):
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    plot(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)


def box(ax, groups, names, colour=PALE):
    ax.boxplot(groups, tick_labels=names, widths=0.6, patch_artist=True, boxprops={"facecolor": colour}, medianprops={"color": "black"})


def boxes(rows, x, levels, y, label, file, width):
    draw(file, lambda ax: box(ax, [rows[y][rows[x] == level] for level in levels], levels), width, ylabel=label)


def right_closed(values, breaks):
    """R's bins hold their right edge and numpy's their left: a value on an edge moves just below it."""
    values = np.asarray(values, dtype=float)
    return np.where(np.isin(values, breaks[1:]), np.nextafter(values, -np.inf), values)


def hists(panels, columns, label, file, width=6, height=3.4, top=None):
    """One histogram for each (title, values, lowest edge, width of a bin, number of bins), side by side or in rows."""
    fig, axes = plt.subplots(math.ceil(len(panels) / columns), columns, figsize=(width, height), layout="constrained", squeeze=False)
    for ax, (title, values, low, step, count) in zip(axes.flat, panels):
        breaks = low + step * np.arange(count + 1)
        ax.hist(right_closed(values, breaks), bins=breaks, color=BLUE, edgecolor="black")
        ax.set(title=title, xlabel=label, ylabel="Frequency", ylim=(0, top))
    fig.savefig(file)
    plt.close(fig)


def line(ax, density, low, high, **style):
    x = np.linspace(low, high, 301)
    ax.plot(x, density(x), linewidth=1, **style)


def area(ax, density, low, high, colour=BLUE):
    x = np.linspace(low, high, 301)
    ax.fill_between(x, density(x), color=colour, linewidth=0)


def curves(file, plot, width=6, height=2.6, xlabel=""):
    def framed(ax):
        plot(ax)
        ax.set_yticks([])
        ax.set_ylim(bottom=0)
    draw(file, framed, width, height, xlabel)

# Swap the normal curve for t.
t18 = stats.t(18).pdf
t20 = stats.t(20).pdf
def t_and_normal(ax):
    line(ax, norm.pdf, -4.2, 4.2, color="black", linestyle=":")
    line(ax, stats.t(2).pdf, -4.2, 4.2, color=BLUE)
curves("t_and_normal.svg", t_and_normal, height=2.8)
def t_degrees(ax):
    for name, density, colour in [("normal", norm.pdf, "black")] + [(f"t, df = {d}", stats.t(d).pdf, c) for d, c in zip([8, 4, 2, 1], ["#1F5C7A", BLUE, "#94C1D6", PALE])]:
        line(ax, density, -3.5, 6, color=colour, label=name)
    ax.legend(frameon=False)
curves("t_degrees.svg", t_degrees, height=3)
def tails(density, ends):
    def plot(ax):
        for low, high in ends:
            area(ax, density, low, high)
        line(ax, density, -4, 4, color="black")
    return plot
curves("t_tail_18.svg", tails(t18, [(-4, -2.1)]))
curves("t_tails_20.svg", tails(t20, [(-4, -1.65), (1.65, 4)]))
d = np.array([1, 2, 3, 17, 18, 19, 20, 400, 500])
critical = pd.DataFrame({"df": d} | {name: stats.t.ppf(share, d) for name, share in [("tail_10", 0.9), ("tail_5", 0.95), ("tail_2_5", 0.975), ("tail_1", 0.99), ("tail_0_5", 0.995)]})
for c in critical.itertuples():
    print(f"df {c.df}: {c.tail_10:.2f} {c.tail_5:.2f} {c.tail_2_5:.2f} {c.tail_1:.2f} {c.tail_0_5:.2f}")
print(f"t with 18 df below -2.10: {stats.t.cdf(-2.1, 18):.4f}; t with 20 df beyond 1.65 on both sides: {2 * stats.t.cdf(-1.65, 20):.4f}")

# Estimate a mean from a small sample.
def one_mean(what, average, sd, n, claimed, level):
    """A mean with its confidence interval, and its test against a claimed value."""
    se = sd / math.sqrt(n)
    t = (average - claimed) / se
    margin = stats.t.ppf(1 - (1 - level) / 2, n - 1) * se
    return {"what": what, "n": n, "mean": average, "sd": sd, "standard_error": se, "claimed": claimed, "t": t, "df": n - 1, "p": 2 * stats.t.cdf(-abs(t), n - 1), "level": level, "lower": average - margin, "upper": average + margin}
def tell(r):
    print(f"{r['what']}: mean {r['mean']:.4f}, {100 * r['level']:.0f}% {r['lower']:.4f} to {r['upper']:.4f}; against {r['claimed']}: t = {r['t']:.2f}, df {r['df']}, p = {r['p']:.2e}")
small = [one_mean("mercury in dolphins", 4.4, 2.3, 19, 0.5, 0.95), one_mean("mercury in white croaker", 0.287, 0.069, 15, 0.5, 0.9), one_mean("sleep in New York", 7.73, 0.77, 25, 8, 0.9)]
for r in small:
    tell(r)
print(f"New Yorkers sleep less than 8 hours: one-sided p = {stats.t.cdf(small[2]['t'], 24):.4f}")

# Compare each swimmer with themselves.
swim = pd.read_csv("data/swim.csv")
wet = swim["wet.suit.velocity"]
dry = swim["swim.suit.velocity"]
gains = wet - dry
def swim_dots(ax):
    # Equal differences are stacked.
    steps = gains.round(2)
    ax.scatter(steps, steps.groupby(steps).cumcount() + 1, color=BLUE, s=60)
    ax.set(xlim=(0.04, 0.12), ylim=(0, 5), yticks=[])
draw("swim_dots.svg", swim_dots, 6, 2, "Difference in swim velocity (m/s)")
def on_values(what, values, claimed, level):
    return one_mean(what, np.mean(values), np.std(values, ddof=1), len(values), claimed, level)
swimmers = on_values("wetsuit minus swimsuit (m/s)", gains, 0, 0.95)
tell(swimmers)
builtin = stats.ttest_rel(wet, dry)
print(f"ttest_rel: t = {builtin.statistic:.2f}, p = {builtin.pvalue:.2e}")

# Compare two separate groups.
def two_means(what, a, b, level):
    """The difference of two means, each group with its own SD (Welch's t-test)."""
    test = stats.ttest_ind(a, b, equal_var=False)
    ends = test.confidence_interval(level)
    difference = np.mean(a) - np.mean(b)
    return {"what": what, "mean_1": np.mean(a), "sd_1": np.std(a, ddof=1), "n_1": len(a), "mean_2": np.mean(b), "sd_2": np.std(b, ddof=1), "n_2": len(b), "difference": difference, "standard_error": difference / test.statistic,
        "t": test.statistic, "df": test.df, "p": test.pvalue, "level": level, "lower": ends.low, "upper": ends.high}
def tell_two(r):
    print(f"{r['what']}: {r['mean_1']:.2f} (SD {r['sd_1']:.2f}, n {r['n_1']}) and {r['mean_2']:.2f} (SD {r['sd_2']:.2f}, n {r['n_2']}), difference {r['difference']:.2f}, {100 * r['level']:.0f}% {r['lower']:.2f} to {r['upper']:.2f}, t = {r['t']:.2f}, df {r['df']:.2f}, p = {r['p']:.2e}")
sheep = pd.read_csv("data/stem_cell.csv")
change = (sheep.after - sheep.before).groupby(sheep.trmt)
cells = change.get_group("esc")
control = change.get_group("ctrl")
hists([("Embryonic stem cells", cells, -10, 2.5, 10), ("Control", control, -10, 2.5, 10)], 1, "Change in heart pumping function (%)", "stem_cells.svg", height=4.8, top=3.5)
hearts = two_means("stem cells and control", cells, control, 0.95)
tell_two(hearts)
print(f"by hand, with df 8: {hearts['difference'] - stats.t.ppf(0.975, 8) * hearts['standard_error']:.2f} to {hearts['difference'] + stats.t.ppf(0.975, 8) * hearts['standard_error']:.2f}")

# Compare birth weights.
births = pd.read_csv("data/births.csv")
smokers = births.weight[births.smoke == "smoker"]
others = births.weight[births.smoke == "nonsmoker"]
hists([("Mother smoked", smokers, 0, 1, 11), ("Mother did not smoke", others, 0, 1, 11)], 1, "Newborn weight (lbs)", "birth_weights.svg", height=4.8)
babies = two_means("newborns of nonsmokers and smokers (lbs)", others, smokers, 0.95)
tell_two(babies)

# Keep pairs together.
unpaired = two_means("wetsuit and swimsuit, as if unpaired", wet, dry, 0.95)
tell_two(unpaired)
print(f"standard error: {swimmers['standard_error']:.4f} for pairs, {unpaired['standard_error']:.4f} without them")

# Look for discrimination in disability support.
ethnicities = ["Hispanic", "White not Hispanic"]
dds = pd.read_csv("data/dds.discr.csv").query("ethnicity in @ethnicities").assign(log_expenditures=lambda t: np.log(t.expenditures))
def aged(cohort):
    return dds[dds["age.cohort"] == cohort]
boxes(dds, "ethnicity", ethnicities, "log_expenditures", "Log expenditures (log(USD))", "dds_log.svg", 6)
boxes(aged("13-17"), "ethnicity", ethnicities, "expenditures", "Expenditures (USD)", "dds_13_17.svg", 4.8)
boxes(aged("22-50"), "ethnicity", ethnicities, "expenditures", "Expenditures (USD)", "dds_22_50.svg", 4.8)
def by_ethnicity(what, people, column):
    return two_means(what, *[people[column][people.ethnicity == e] for e in ethnicities], 0.95)
support = [by_ethnicity("log expenditures, all ages", dds, "log_expenditures"), by_ethnicity("expenditures, ages 13-17", aged("13-17"), "expenditures"), by_ethnicity("expenditures, ages 22-50", aged("22-50"), "expenditures")]
for r in support:
    tell_two(r)
# Groups with the same SD can share one estimate of it.
shared = stats.ttest_ind(cells, control)
print(f"stem cells, pooled SD: t = {shared.statistic:.3f}, df {shared.df:.0f}, p = {shared.pvalue:.5f}")

# Plan a study with enough power.
def error_of(n):
    return np.sqrt(2 * 12**2 / n)
def power_of(n):
    """The chance of a result beyond the lower limit when the true difference is -3."""
    return norm.cdf(-norm.ppf(0.975) + 3 / error_of(n))
for n in [100, 500, 251, 252]:
    print(f"{n} per group: standard error {error_of(n):.2f}, limits at {norm.ppf(0.975) * error_of(n):.2f}, power {power_of(n):.4f}")
def bells(n, parts, file):
    """The curves for a true difference of 0 and of -3, and the limits of the rejection region."""
    se = error_of(n)
    nothing, real = norm(0, se).pdf, norm(-3, se).pdf
    limit = norm.ppf(0.975) * se
    top = nothing(0)
    def plot(ax):
        if "real" in parts:
            area(ax, real, -10, -limit, "#F7B5A6")
            line(ax, real, -10, 10, color=RED)
            ax.text(-6.4, top * 0.9, "true difference -3", color=RED, ha="center")
        line(ax, nothing, -10, 10, color=BLUE)
        ax.text(5.8, top * 0.9, "no difference", color=BLUE, ha="center")
        if "limits" in parts:
            ax.vlines([-limit, limit], 0, top * 0.95, color="black", linestyle=":")
        if "words" in parts:
            for x, words in [(-6, "reject"), (0, "do not reject"), (6, "reject")]:
                ax.text(x, top * 0.35, words, ha="center")
        if "gaps" in parts:
            for low, high, height, at, words, colour in [(-3, -limit, 0.12, -3.9, "0.84 SE", GREEN), (-limit, 0, 0.06, 0.9, "1.96 SE", "black")]:
                ax.plot([low, high], [top * height] * 2, color=colour)
                ax.text(at, top * height, words, color=colour, ha="center", va="center")
        ax.set_xticks(range(-9, 10, 3))
    curves(file, plot, 7, 2.6, "Difference of the means (mmHg)")
bells(100, ["null"], "power_null.svg")
bells(100, ["limits", "words"], "power_limits.svg")
bells(100, ["real", "limits"], "power_100.svg")
bells(500, ["real", "limits"], "power_500.svg")
bells(252, ["real", "limits", "gaps"], "power_80.svg")
def power_curve(ax):
    sizes = 20 * 250 ** (np.arange(201) / 200)
    ax.axhline(0.8, color="black", linestyle="--", linewidth=1)
    ax.plot(sizes, power_of(sizes), color=BLUE, linewidth=2)
    ticks = [20, 50, 100, 200, 500, 1000, 2000, 5000]
    ax.set(xscale="log", ylim=(0, 1.04), xticks=ticks, xticklabels=ticks)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
draw("power_curve.svg", power_curve, 7, xlabel="Sample size per group", ylabel="Power")
def study(what, difference, sd, power):
    """The size of each group, from the normal formula and from the t distribution."""
    def short(n):
        df = 2 * (n - 1)
        return stats.nct.sf(stats.t.ppf(0.975, df), df, difference / sd * math.sqrt(n / 2)) - power
    return {"what": what, "difference": difference, "sd": sd, "power": power, "n_normal": 2 * sd**2 * (norm.ppf(0.975) + norm.ppf(power)) ** 2 / difference**2, "n_t": brentq(short, 2, 10000, xtol=1e-10)}
studies = [study("blood pressure (mmHg)", 3, 12, 0.8), study("surveys completed", 0.5, 2.2, 0.8), study("corn (lbs per plot)", 40, 94, 0.9)]
for s in studies:
    print(f"{s['what']}: {s['n_normal']:.2f} per group from the normal formula, {s['n_t']:.2f} from t")

# Compare several groups at once.
toy = pd.read_csv("data/toy_anova.csv")
draw("toy_groups.svg", lambda ax: ax.scatter(toy.group, toy.outcome, color=BLUE, alpha=0.4, linewidth=0), ylabel="Outcome")
famuss = pd.read_csv("data/famuss.csv")
genotypes = ["CC", "CT", "TT"]
strength = [famuss["ndrm.ch"][famuss["actn3.r577x"] == g] for g in genotypes]
boxes(famuss, "actn3.r577x", genotypes, "ndrm.ch", "Change in arm strength (%)", "famuss_boxes.svg", 4.5)
for g, values in zip(genotypes, strength):
    print(f"{g}: n {len(values)}, mean {values.mean():.2f}, SD {values.std():.2f}")
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.2), layout="constrained", sharey=True)
for ax, g, values in zip(axes, genotypes, strength):
    ax.scatter(norm.ppf((np.arange(len(values)) + 0.5) / len(values)), np.sort(values), s=10, color=BLUE)
    low, high = np.quantile(values, [0.25, 0.75])
    slope = (high - low) / (2 * norm.ppf(0.75))
    ends = np.array([-2.5, 2.5])
    ax.plot(ends, low + slope * (ends + norm.ppf(0.75)), color="black", linewidth=1)
    ax.set(title=g, xlabel="Theoretical quantiles")
axes[0].set_ylabel("Change in arm strength (%)")
fig.savefig("famuss_qq.svg")
plt.close(fig)
def variances(what, groups):
    f, p = stats.f_oneway(*groups)
    everyone = np.concatenate(groups)
    ss_2 = sum(((g - np.mean(g)) ** 2).sum() for g in groups)
    ss_1 = ((everyone - everyone.mean()) ** 2).sum() - ss_2
    df_1, df_2 = len(groups) - 1, len(everyone) - len(groups)
    return {"what": what, "n": len(everyone), "df_1": df_1, "df_2": df_2, "ss_1": ss_1, "ss_2": ss_2, "ms_1": ss_1 / df_1, "ms_2": ss_2 / df_2, "f": f, "p": p}
def tell_f(a):
    print(f"{a['what']}: MSG {a['ms_1']:.4f}, MSE {a['ms_2']:.4f}, F = {a['f']:.3f} with {a['df_1']} and {a['df_2']} df, p = {a['p']:.4f}")
muscle = variances("arm strength by genotype", strength)
tell_f(muscle)
f_density = stats.f(2, 592).pdf
def f_curve(ax):
    area(ax, f_density, muscle["f"], 6)
    line(ax, f_density, 0, 6, color="black")
curves("f_curve.svg", f_curve, xlabel="F")

# Find out which groups differ.
def pairs_of(what, names, groups):
    """Every pair of groups, with the SD shared by all groups."""
    within = variances(what, groups)
    rows = []
    for (name_a, a), (name_b, b) in itertools.combinations(zip(names, groups), 2):
        t = (np.mean(a) - np.mean(b)) / math.sqrt(within["ms_2"] * (1 / len(a) + 1 / len(b)))
        rows.append({"what": f"{name_a} and {name_b}", "difference": np.mean(a) - np.mean(b), "t": t, "p": 2 * stats.t.cdf(-abs(t), within["df_2"])})
    return [{**r, "p_bonferroni": min(1.0, r["p"] * len(rows))} for r in rows]
def tell_pair(r):
    print(f"{r['what']}: difference {r['difference']:.2f}, t = {r['t']:.2f}, p = {r['p']:.3f}, times the number of pairs {r['p_bonferroni']:.3f}")
genotype_pairs = pairs_of("arm strength", genotypes, strength)
print(f"shared SD {math.sqrt(muscle['ms_2']):.2f}, each p-value to compare with {0.05 / 3:.4f}")
for r in genotype_pairs:
    tell_pair(r)

# Practise on pairs.
climate = pd.read_csv("data/climate70.csv")
warmer = climate.dx90_2018 - climate.dx90_1948
hists([("", warmer, -70, 10, 13)], 1, "Days above 90 °F, 2018 minus 1948", "climate_days.svg")
students = pd.read_csv("data/hsb2.csv")
def reading_writing(ax):
    box(ax, [students.read, students.write], ["reading", "writing"], "white")
    ax.scatter(np.repeat([1, 2], 200), np.concatenate([students.read, students.write]), s=14, color=BLUE, alpha=0.25, linewidth=0, zorder=3)
draw("reading_writing.svg", reading_writing, 4.2, ylabel="Score")
reading_gap = students.read - students.write
hists([("", reading_gap, -25, 5, 10)], 1, "Reading minus writing score", "reading_minus_writing.svg")
gifted = pd.read_csv("data/gifted.csv")
parents = gifted.motheriq - gifted.fatheriq
hists([("Mother's IQ", gifted.motheriq, 100, 5, 8), ("Father's IQ", gifted.fatheriq, 105, 2.5, 10), ("Difference", parents, -20, 5, 8)], 3, "", "gifted_iq.svg", 7.2, 3)
def fridays(kind):
    return pd.read_csv("data/friday.csv").query("type == @kind").assign(gap=lambda t: t.sixth - t.thirteenth)
traffic = fridays("traffic")
accidents = fridays("accident")
hists([("Friday the 6th", traffic.sixth, 115000, 5000, 6), ("Friday the 13th", traffic.thirteenth, 110000, 5000, 7), ("Difference", traffic.gap, 0, 1000, 5)], 3, "Cars", "friday_traffic.svg", 7.2, 3)
hists([("Friday the 6th", accidents.sixth, 2, 2, 6), ("Friday the 13th", accidents.thirteenth, 2, 2, 6), ("Difference", accidents.gap, -8, 2, 6)], 3, "Admissions", "friday_accidents.svg", 7.2, 3)
prison = pd.read_csv("data/prison.csv")
lowered = [prison[f"pre_trt{k}"] - prison[f"post_trt{k}"] for k in (1, 2, 3)]
hists([(f"Treatment {i + 1}", lowered[i], -30, 10, 8) for i in range(3)], 3, "Drop in score", "prison_scores.svg", 7.2, 3)
paired = [on_values("days above 90 F, 2018 minus 1948", warmer, 0, 0.9), on_values("reading minus writing score", reading_gap, 0, 0.95), on_values("mother's minus father's IQ", parents, 0, 0.95),
    on_values("cars, 6th minus 13th", traffic.gap, 0, 0.95), on_values("admissions, 6th minus 13th", accidents.gap, 0, 0.95)] + [on_values(f"drop in score, treatment {i + 1}", lowered[i], 0, 0.95) for i in range(3)]
for r in paired:
    tell(r)

# Practise on two groups.
def drawn(column, rows):
    """The rows R drew at random for the book, counted from 1."""
    return column.to_numpy()[np.array(rows) - 1]
diamonds = pd.read_csv("data/diamonds.csv")
point_price = diamonds.price / (diamonds.carat * 100)
one_carat = drawn(point_price, [7887, 15881, 9680, 17965, 19522, 3197, 11568, 18217, 12021, 10445, 20198, 10370, 14227, 12347, 4687, 18231, 7125, 2947, 8516, 19630, 17919, 14427, 13519])
just_under = point_price[diamonds.carat == 0.99]
draw("diamonds.svg", lambda ax: box(ax, [just_under, one_carat], ["0.99 carats", "1 carat"]), 4.2, ylabel="Price per point (US$)")
chicks = pd.read_csv("data/chickwts.csv")
feeds = ["casein", "horsebean", "linseed", "meatmeal", "soybean", "sunflower"]
def fed(feed):
    return chicks.weight[chicks.feed == feed]
boxes(chicks, "feed", feeds, "weight", "Weight (g)", "chicks.svg", 7.2)
cars = pd.read_csv("data/fuel_eff.csv")
automatic = [983, 711, 242, 514, 690, 975, 581, 1010, 742, 111, 127, 857, 1059, 703, 860, 817, 800, 337, 575, 803, 990, 738, 607, 224, 941, 1087]
manual = [360, 161, 262, 1, 490, 667, 1046, 73, 672, 243, 24, 58, 106, 11, 232, 253, 911, 90, 523, 411, 525, 642, 321, 80, 188, 688]
draw("fuel_city.svg", lambda ax: box(ax, [drawn(cars.city_mpg, automatic), drawn(cars.city_mpg, manual)], ["automatic", "manual"]), 4.2, ylabel="City MPG")
draw("fuel_highway.svg", lambda ax: box(ax, [drawn(cars.hwy_mpg, automatic), drawn(cars.hwy_mpg, manual)], ["automatic", "manual"]), 4.2, ylabel="Highway MPG")
compared = [two_means("price per point, 0.99 and 1 carat (US$)", just_under, one_carat, 0.95), two_means("chicks on linseed and horsebean (g)", fed("linseed"), fed("horsebean"), 0.95), two_means("chicks on casein and soybean (g)", fed("casein"), fed("soybean"), 0.95),
    two_means("city MPG, manual and automatic", drawn(cars.city_mpg, manual), drawn(cars.city_mpg, automatic), 0.95), two_means("highway MPG, manual and automatic", drawn(cars.hwy_mpg, manual), drawn(cars.hwy_mpg, automatic), 0.98)]
for r in compared:
    tell_two(r)

# Practise on several groups.
def split(rows, group, levels, column):
    return [rows[column][rows[group] == level] for level in levels]
survey = pd.read_csv("data/survey.csv").dropna().query("gpa <= 4")
majors = ["arts and humanities", "natural sciences", "social sciences"]
boxes(survey, "major", majors, "gpa", "GPA", "gpa_major.svg", 6.4)
workers = pd.read_csv("data/gss2010.csv").dropna(subset=["hrs1", "degree"])
degrees = ["LT HIGH SCHOOL", "HIGH SCHOOL", "JUNIOR COLLEGE", "BACHELOR", "GRADUATE"]
boxes(workers, "degree", degrees, "hrs1", "Hours worked per week", "work_hours.svg", 7.6)
schools = ["primary", "lower middle", "upper middle", "technical", "college"]
families = pd.read_csv("data/china.csv").dropna(subset=["gender", "child_care", "edu"]).query("child_care != -99 and edu != 9")
families["school"] = [schools[int(e) - 1] for e in families.edu]
boxes(families, "school", schools, "child_care", "Child care hours per week", "child_care.svg", 7.6)
several = [muscle, variances("chick weight by feed", split(chicks, "feed", feeds, "weight")), variances("GPA by major", split(survey, "major", majors, "gpa")), variances("work hours by degree", split(workers, "degree", degrees, "hrs1")),
    variances("child care hours by schooling", split(families, "school", schools, "child_care")), variances("drop in score by treatment", lowered)]
for r in several:
    tell_f(r)
treatment_pairs = pairs_of("drop in score", ["treatment 1", "treatment 2", "treatment 3"], lowered)
for r in treatment_pairs:
    tell_pair(r)

# Save the results.
for rows, file in [(critical, "critical_t.csv"), (small + [swimmers] + paired, "one_mean.csv"), ([hearts, babies, unpaired] + support + compared, "two_means.csv"), (studies, "studies.csv"), (several, "anova.csv"), (genotype_pairs + treatment_pairs, "pairs.csv")]:
    pd.DataFrame(rows).to_csv(file, index=False)
print("saved 6 tables and 34 plots")
