"""The lesson in statsmodels, scipy, pandas and matplotlib, written by us: the same intervals, tests,
tables and plots, with matplotlib's own look. Run from the lesson's folder, with data/ beside it."""
import math

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import binom, chi2, hypergeom, norm
from statsmodels.stats.proportion import proportion_confint, proportions_ztest

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED, GREEN, PALE = "#569BBD", "#F05133", "#4C721D", "#C6DEE9"


def draw(file, plot, xlabel="", ylabel="", width=5.6, height=3.2):
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    plot(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)


def columns(x, y, marked, xlabel, ylabel, file):
    draw(file, lambda ax: ax.bar(x, y, color=np.where(marked, RED, PALE), edgecolor="black"), xlabel, ylabel)


# Estimate one proportion.
def interval(what, estimate, std_error, level=0.95):
    """The interval of an estimate that is nearly normal: estimate ± z × standard error."""
    margin = norm.ppf(1 - (1 - level) / 2) * std_error
    return {"what": what, "estimate": estimate, "std_error": std_error, "level": level, "lower": estimate - margin, "upper": estimate + margin}
def share(p, n):
    return math.sqrt(p * (1 - p) / n)
def tell(i):
    print(f"{i['what']}: {i['estimate']:.4f}, {100 * i['level']:.0f}% interval {i['lower']:.4f} to {i['upper']:.4f}")
melanoma = interval("melanoma, response", 21 / 52, share(21 / 52, 52))
ebola = interval("quarantine after Ebola", 0.82, share(0.82, 1042))
tell(melanoma)
tell(ebola)
low, high = proportion_confint(21, 52, method="normal")
print(f"proportion_test: {low:.4f} to {high:.4f}")

# Test one proportion.
def z_test(what, distance, std_error, alternative="two-sided"):
    """How many standard errors an estimate is from the value under the null hypothesis."""
    z = distance / std_error
    return {"what": what, "distance": distance, "std_error": std_error, "z": z, "p": norm.sf(z) if alternative == "larger" else 2 * norm.sf(abs(z))}
def tell_z(t):
    print(f"{t['what']}: z = {t['z']:.3f}, p = {t['p']:.4f}")
surgery = z_test("lung cancer surgery against 0.60", 80 / 120 - 0.6, share(0.6, 120))
response = z_test("melanoma, more than 0.30", 21 / 52 - 0.3, share(0.3, 52), "larger")
active = z_test("active adults, more than 0.50", 76 / 135 - 0.5, share(0.5, 135), "larger")
for t in [surgery, response, active]:
    tell_z(t)
print(f"expected under the null: {120 * 0.6:.0f} and {120 * 0.4:.0f} patients; two-sided for melanoma p = {2 * response['p']:.4f}")

# Use exact probabilities when counts are small.
def exact(what, p):
    return {"what": what, "p": p}
def tell_p(e):
    print(f"{e['what']}: p = {e['p']:.4e}")
avastin = exact("Avastin against 0.05, twice the upper tail", 2 * stats.binomtest(24, 85, 0.05, "greater").pvalue)
liver = exact("liver donors, less than 0.10", stats.binomtest(3, 62, 0.1, "less").pvalue)
tell_p(avastin)
tell_p(liver)
print(f"expected responses {85 * 0.05:.2f}, expected complications {62 * 0.1:.1f}; 0 to 3 complications by hand: {binom.pmf(range(4), 62, 0.1).sum():.4f}")
k = np.arange(17)
columns(k, binom.pmf(k, 62, 0.1), k <= 3, "Complications in 62 surgeries", "Probability if p = 0.10", "liver_exact.svg")

# Choose how many to ask.
def size(what, p, margin, level=0.95):
    needed = (norm.ppf(1 - (1 - level) / 2) / margin) ** 2 * p * (1 - p)
    return {"what": what, "p": p, "margin": margin, "level": level, "needed": needed, "n": math.ceil(needed)}
def tell_n(s):
    print(f"{s['what']}: {s['needed']:.2f}, so {s['n']}")
organs = size("organ grafts, within 0.10", 0.5, 0.1)
congress = size("approval of Congress, within 0.04", 0.19, 0.04)
tell_n(organs)
tell_n(congress)
print(f"the quick rule, 1 over the margin squared: {1 / 0.1 ** 2:.0f}")

# Compare two proportions.
def gap(what, p1, n1, p2, n2, level=0.95):
    return interval(what, p1 - p2, math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2), level)
def gap_test(what, p1, n1, p2, n2):
    """Under the null hypothesis both groups share one proportion."""
    pooled = (p1 * n1 + p2 * n2) / (n1 + n2)
    return z_test(what, p1 - p2, math.sqrt(pooled * (1 - pooled) * (1 / n1 + 1 / n2)))
wording = gap("health law, original minus reversed order", 0.47, 771, 0.34, 732, 0.9)
deaths = gap("breast cancer deaths, mammogram minus control", 500 / 44925, 44925, 505 / 44910, 44910)
deaths_test = gap_test("breast cancer deaths", 500 / 44925, 44925, 505 / 44910, 44910)
tell(wording)
tell(deaths)
tell_z(deaths_test)
z, p = proportions_ztest([500, 505], [44925, 44910])
print(f"proportion_test: z = {z:.3f}, p = {p:.4f}")

# Count what you would expect.
def cells_of(names, observed, expected):
    return [{"what": n, "observed": int(o), "expected": float(e), "residual": float((o - e) / math.sqrt(e))} for n, o, e in zip(names, np.ravel(observed), np.ravel(expected))]
def independence(what, rows, names, columns):
    """The chi-square test of a table without a correction, and a row for each cell."""
    test = stats.chi2_contingency(rows, correction=False)
    return {"row": {"what": what, "statistic": test.statistic, "df": test.dof, "p": test.pvalue},
            "cells": cells_of([f"{what}: {r}, {c}" for r in names for c in columns], rows, test.expected_freq)}
def tell_table(t):
    r = t["row"]
    print(f"{r['what']}: chi-square {r['statistic']:.4f}, df {r['df']}, p = {r['p']:.2e}")
def tell_cells(t):
    for c in t["cells"]:
        print(f"    {c['what'].split(': ')[-1]}: {c['observed']} seen, {c['expected']:.2f} expected, residual {c['residual']:.2f}")
mammogram = independence("mammograms", [[500, 44425], [505, 44405]], ["mammogram", "control"], ["died", "alive"])
hiv = independence("HIV in infants", [[60, 27], [87, 113]], ["virologic failure", "stable disease"], ["nevirapine", "lopinavir"])
for t in [mammogram, hiv]:
    tell_table(t)
    tell_cells(t)

# Turn chi-square into a p-value.
def curves(ax):
    x = np.linspace(0, 25, 251)
    for df, colour in zip([2, 4, 9], [BLUE, RED, GREEN]):
        ax.plot(x, chi2.pdf(x, df), color=colour, linewidth=2, label=df)
    ax.set_yticks([])
    ax.legend(title="Degrees of freedom")
def beyond(ax):
    x = np.linspace(mammogram["row"]["statistic"], 5, 251)
    ax.fill_between(x, chi2.pdf(x, 1), color=BLUE, linewidth=0)
    ax.plot(x, chi2.pdf(x, 1), color="black", linewidth=1)
    ax.set_yticks([])
draw("chi_square_curves.svg", curves, width=6.5)
draw("mammogram_p.svg", beyond, width=4.4, height=2.4)
print(f"mammograms: z squared {deaths_test['z'] ** 2:.4f} is chi-square {mammogram['row']['statistic']:.4f}")
upper = {"p300": 0.3, "p200": 0.2, "p100": 0.1, "p050": 0.05, "p020": 0.02, "p010": 0.01, "p005": 0.005, "p001": 0.001}
critical = pd.DataFrame([{"what": f"{df} df", **{name: chi2.isf(p, df) for name, p in upper.items()}} for df in range(1, 8)])
print("cut-offs for p = 0.05: " + ", ".join(f"{x:.2f}" for x in critical.p050))
corrected = stats.chi2_contingency([[60, 27], [87, 113]])
print(f"HIV with Yates' correction: chi-square {corrected.statistic:.4f}, p = {corrected.pvalue:.2e}")

# See which cells stand out.
famuss = pd.read_csv("data/famuss.csv")
races = ["African Am", "Asian", "Caucasian", "Hispanic", "Other"]
genotypes = ["CC", "CT", "TT"]
by_race = pd.crosstab(famuss["race"], famuss["actn3.r577x"]).loc[races, genotypes]
race = independence("genotype by race", by_race, races, genotypes)
tell_table(race)
tell_cells(race)
def stacked(ax):
    shares = by_race.div(by_race.sum(axis=1), axis=0)
    bottom = np.zeros(5)
    for genotype, colour in zip(genotypes, [RED, PALE, BLUE]):
        ax.bar(races, shares[genotype], bottom=bottom, width=0.7, color=colour, edgecolor="black", label=genotype)
        bottom += shares[genotype].to_numpy()
    ax.legend(title="Genotype", loc="center left", bbox_to_anchor=(1, 0.5))
draw("race_genotype.svg", stacked, ylabel="Share of the group", width=6.4)
trial = pd.read_csv("data/LEAP.csv")
leap = independence("peanuts", pd.crosstab(trial["treatment.group"], trial["overall.V60.outcome"]), ["avoided", "eaten"], ["allergic", "not allergic"])
tell_table(leap)
tell_cells(leap)
print(f"peanuts with Yates' correction: chi-square {stats.chi2_contingency([[36, 227], [5, 262]]).statistic:.2f}")

# Add up the tables: Fisher's exact test.
# 17 of 29 patients were cured. How many of them are among the 16 with an infusion?
cured = np.arange(4, 17)
probability = hypergeom.pmf(cured, 29, 16, 17)
as_unlikely = probability <= hypergeom.pmf(13, 29, 16, 17) * 1.0000001
for n, chance in zip(cured[as_unlikely], probability[as_unlikely]):
    print(f"{n} of 17 cured with an infusion: probability {chance:.2e}")
columns(cured, probability, as_unlikely, "Cured with an infusion, of 17 cured", "Probability if it does not matter", "infusion_tables.svg")
def fisher(what, a, b, c, d, alternative="two-sided"):
    return exact(what, stats.fisher_exact([[a, b], [c, d]], alternative).pvalue)
infusion_one = fisher("infusion, one-sided", 13, 3, 4, 9, "greater")
infusion_two = fisher("infusion, two-sided", 13, 3, 4, 9)
tell_p(infusion_one)
tell_p(infusion_two)
print(f"cured with an infusion, expected {16 * 17 / 29:.2f}")

# Test counts against a model.
def fits(what, observed, shares, names):
    expected = sum(observed) * np.array(shares)
    test = stats.chisquare(observed, expected)
    return {"row": {"what": what, "statistic": test.statistic, "df": len(names) - 1, "p": test.pvalue}, "cells": cells_of([f"{what}: {n}" for n in names], observed, expected)}
census = fits("volunteers and census", [27, 55, 467, 46], [0.128, 0.01, 0.804, 0.058], ["African American", "Asian", "Caucasian", "other"])
mendel = fits("Arabidopsis 1:2:1", [84, 233, 134], [0.25, 0.5, 0.25], ["AA", "AB", "BB"])
for t in [census, mendel]:
    tell_table(t)
    tell_cells(t)

# Start from the cases.
print(f"no case among 1000 births: probability {binom.pmf(0, 1000, 0.0019):.3f} at 1.9 in 1000, {binom.pmf(0, 1000, 0.003):.3f} at 3")
ssri = independence("SSRI and newborns", [[14, 6], [323, 830]], ["exposed", "unexposed"], ["ill", "healthy"])
tell_table(ssri)
tell_cells(ssri)
ssri_exact = fisher("SSRI and newborns", 14, 6, 323, 830)
tell_p(ssri_exact)
def odds(what, a, b, c, d):
    """Of exposed with, exposed without, unexposed with, unexposed without."""
    return {"what": "odds ratio: " + what, "value": a * d / (b * c)}
def risk(what, a, b, c, d):
    return {"what": "relative risk: " + what, "value": (a / (a + b)) / (c / (c + d))}
def tell_m(m):
    print(f"{m['what']} {m['value']:.3f}")
measured = [risk("failure with nevirapine", 60, 87, 27, 113), odds("failure with nevirapine", 60, 87, 27, 113), odds("ill newborn with SSRI", 14, 6, 323, 830)]
for m in measured:
    tell_m(m)
print(f"failure: {60 / 147:.1%} with nevirapine, {27 / 140:.1%} with lopinavir, {60 / 147 - 27 / 140:.1%} more")

# Practise on one proportion.
polls = [("road test at 65", "Road test", 0.66, 1018, 0.95), ("fireworks", "Fireworks", 0.56, 600, 0.95), ("equality", "Equality", 0.82, 1390, 0.95), ("legal marijuana", "Marijuana", 0.61, 1578, 0.95),
         ("health plan, independents", "Health plan", 0.55, 617, 0.95), ("court ruling", "Court", 0.46, 1012, 0.95), ("study abroad", "Abroad", 0.55, 1509, 0.9), ("suffering in Greece", "Greece", 0.25, 1000, 0.95)]
poll_intervals = [interval(what, p, share(p, n), level) for what, _, p, n, level in polls]
for i in poll_intervals:
    print(f"{i['what']}: {i['lower']:.4f} to {i['upper']:.4f}, margin {i['upper'] - i['estimate']:.4f}")
def whiskers(ax):
    ax.axhline(0.5, color="black", linestyle="--", linewidth=1)
    ax.errorbar([p[1] for p in polls], [p[2] for p in polls], yerr=[i["upper"] - i["estimate"] for i in poll_intervals], fmt="o", color=BLUE, ecolor="black", elinewidth=1)
draw("poll_intervals.svg", whiskers, ylabel="Share who say yes", width=7.2)
one_more = [interval("students who smoke", 40 / 200, share(0.2, 200)), interval("contraceptive pills", 15 / 100, share(0.15, 100))]
for i in one_more:
    tell(i)
one_tests = [z_test("health plan, more than 0.50", 0.55 - 0.5, share(0.5, 617), "larger"), z_test("12% vegetarians among 125", 0.12 - 0.08, share(0.08, 125)), z_test("12% vegetarians among 250", 0.12 - 0.08, share(0.08, 250)),
             z_test("85% optimists among 60", 0.85 - 0.77, share(0.77, 60)), z_test("85% optimists among 120", 0.85 - 0.77, share(0.77, 120))]
for t in one_tests:
    tell_z(t)
pill = exact("contraceptive pills, more than 0.05", stats.binomtest(6, 50, 0.05, "greater").pvalue)
tell_p(pill)
sizes = [size("legal marijuana, within 0.02", 0.61, 0.02), size("health plan, within 0.01 at 90%", 0.55, 0.01, 0.9), size("liver damage, within 0.02 at 98%", 0.5, 0.02, 0.98), size("students who smoke, within 0.02", 0.2, 0.02)]
for s in sizes:
    tell_n(s)
print(f"liver damage at 20 dollars each: {20 * sizes[2]['n']} dollars")

# Practise on two proportions.
gaps = [gap("health plan, Democrats minus independents", 0.79, 347, 0.55, 617), gap("too little sleep, California minus Oregon", 0.08, 11545, 0.088, 4691), gap("remdesivir minus placebo", 103 / 158, 158, 45 / 78, 78)]
for i in gaps:
    tell(i)
gap_tests = [gap_test("too little sleep, California and Oregon", 0.08, 11545, 0.088, 4691), gap_test("remdesivir and placebo", 103 / 158, 158, 45 / 78, 78), gap_test("no vitamins, autism and typical", 111 / 254, 254, 70 / 229, 229),
             gap_test("short sleep, truck drivers and others", 35 / 203, 203, 35 / 292, 292), gap_test("diabetes, employed and unemployed", 0.015, 47774, 0.025, 5855)]
for t in gap_tests:
    tell_z(t)
print(f"smallest expected count: bruised woman {20 * 20 / 45:.1f}, heart transplants {34 * 28 / 103:.1f}")

# Practise on tables.
support = independence("quitting with a support group", [[40, 110], [30, 120]], ["patch and support", "patch only"], ["quit", "still smoke"])
worm = independence("parasitic worm", [[52, 2], [31, 24], [42, 14]], ["three drugs", "two drugs", "two drugs yearly"], ["clear", "not clear"])
prevend = pd.read_csv("data/prevend.samp.csv")
schools = independence("statins by education", pd.crosstab(prevend.Statin, prevend.Education), ["nonuser", "user"], ["primary", "lower secondary", "upper secondary", "university"])
coffee = independence("coffee and depression", [[670, 373, 905, 564, 95], [11545, 6244, 16329, 11726, 2288]], ["depression", "none"], ["1 cup a week or less", "2 to 6 a week", "1 a day", "2 to 3 a day", "4 or more a day"])
nets = independence("mosquito nets", [[22, 78], [30, 70]], ["net", "no net"], ["malaria", "none"])
fraud = independence("claims by size", [[10, 17, 4], [90, 33, 16]], ["not allowed", "allowed"], ["small", "medium", "large"])
tables = [support, worm, schools, coffee, nets, fraud]
for t in tables:
    tell_table(t)
for t in [support, schools, fraud]:
    tell_cells(t)
print(f"depression, 2 to 6 cups a week: {coffee['cells'][1]['expected']:.2f} expected, adds {coffee['cells'][1]['residual'] ** 2:.2f}; depressed overall {2607 / 50739:.1%}")
malaria = risk("malaria without a net", 30, 70, 22, 78)
tell_m(malaria)

# Practise on small counts, models and cases.
small = [fisher("tuberculosis treatment stopped, diabetes", 0, 54, 54, 1126), fisher("anxiety and company", 12, 5, 4, 9), fisher("salt and cardiovascular death", 5, 30, 2, 23), fisher("weight-loss drug and disorder", 10, 2000, 7, 4000)]
for e in small:
    tell_p(e)
print(f"anxiety: this table {hypergeom.pmf(12, 30, 17, 16):.4f}; salt: {', '.join(f'{x:.4f}' for x in hypergeom.pmf([5, 6, 7], 60, 7, 35))} for 5, 6 and 7 with much salt")
models = [fits("textbook", [71, 30, 25], [0.6, 0.25, 0.15], ["bought", "printed", "online"]), fits("barking deer", [4, 16, 61, 345], [0.048, 0.147, 0.396, 0.409], ["woods", "grass", "deciduous forest", "other"])]
for t in models:
    tell_table(t)
    tell_cells(t)
retrospective = [independence("early diabetes", [[15, 25], [5, 55]], ["50 or younger", "older"], ["cardiovascular disease", "none"]), independence("farm children", [[19, 939], [11566, 263757]], ["farm", "no farm"], ["asthma", "none"]),
                 independence("green tea", [[17, 30], [283, 541]], ["tea", "no tea"], ["carcinoma", "none"])]
for t in retrospective:
    tell_table(t)
more = [odds("cardiovascular disease with later diabetes", 5, 55, 15, 25), odds("survival with blood thinner", 14, 26, 11, 39), risk("survival with blood thinner", 14, 26, 11, 39), odds("disorder with weight-loss drug", 10, 7, 2000, 4000),
        odds("asthma on a farm", 19, 939, 11566, 263757), risk("asthma on a farm", 19, 939, 11566, 263757), odds("carcinoma with green tea", 17, 30, 283, 541)]
for m in more:
    tell_m(m)

every_table = [mammogram, hiv, race, leap, census, mendel, ssri] + tables + models + retrospective
def save(rows, file):
    pd.DataFrame(rows).to_csv(file, index=False)
save([melanoma, ebola, wording, deaths] + poll_intervals + one_more + gaps, "intervals.csv")
save([surgery, response, active, deaths_test] + one_tests + gap_tests, "z_tests.csv")
save([avastin, liver, infusion_one, infusion_two, ssri_exact, pill] + small, "exact.csv")
save([organs, congress] + sizes, "sizes.csv")
save([t["row"] for t in every_table], "chi_square.csv")
save([c for t in every_table for c in t["cells"]], "cells.csv")
save(measured + [malaria] + more, "measures.csv")
save(critical, "critical_values.csv")
