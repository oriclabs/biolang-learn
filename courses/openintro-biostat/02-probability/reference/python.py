"""The lesson in numpy, pandas and matplotlib, written by us: rdata reads the book's R data file,
and the plots are matplotlib's own. Run from the lesson's folder, with data/ beside it."""
import itertools
import warnings

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED, GREEN, PALE, GREY, PLAIN = "#569BBD", "#F05133", "#4C721D", "#C6DEE9", "#D9D9D9", "#555555"


def draw(file, plot, width=6, height=3.2, xlabel="", ylabel=""):
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    plot(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)


def tiles(file, cells, columns, rows, xlabel, ylabel, width, height):
    """A square for each (column, row, label, colour); the first row is at the top."""
    def plot(ax):
        for x, y, label, colour in cells:
            ax.add_patch(plt.Rectangle((x - 0.5, y - 0.5), 1, 1, facecolor=colour, edgecolor="black"))
            ax.text(x, y, label, ha="center", va="center")
        ax.set_xlim(-0.5, len(columns) - 0.5)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_xticks(range(len(columns)), columns)
        ax.set_yticks(range(len(rows)), rows)
    draw(file, plot, width, height, xlabel, ylabel)


def tree(file, branches, titles, root, height):
    """Branches (level, from, y, probability, name of the end, colour), from left to right."""
    def plot(ax):
        for level, start, y, p, label, colour in branches:
            ax.plot([level - 0.72, level - 0.28], [start, y], color=colour, linewidth=1)
            ax.text(level - 0.5, (start + y) / 2 + 0.008, p, ha="center", va="bottom", fontsize=8)
            ax.text(level, y, label, ha="center", va="center", fontsize=9)
        ax.text(0, 0.5, root, ha="center", va="center", fontsize=9)
        for level, title in enumerate(titles):
            ax.text(level, 1.08, title, ha="center", va="center")
        ax.set_xlim(-0.3, len(titles) - 0.6)
        ax.set_ylim(-0.06, 1.12)
        ax.axis("off")
    draw(file, plot, 7.2, height)


def cross(mother, father):
    """A child gets one of the mother's two copies and, independently, one of the father's."""
    return [(m, f, " ".join(sorted([m, f]))) for m in mother for f in father]


def share_of(children, genotype):
    return np.mean([child == genotype for _, _, child in children])


def square(children, levels, shaded, titles, file):
    cells = [(levels.index(f), levels.index(m), child, BLUE if child == shaded else GREY) for m, f, child in children]
    tiles(file, cells, levels, levels, *titles, 3.8, 3.4)


def cat_tree(groups, titles, marked, colour, file):
    """Groups are (name, probability, [(name, probability, P(blind)), ...]); marked lists the coloured paths."""
    second = len(groups[0][2])
    end = lambda g, k, e: 1 - (g * second * 2 + k * 2 + e + 0.5) / (len(groups) * second * 2)
    on = lambda *path: colour if any(m[: len(path)] == path for m in marked) else PLAIN
    branches = []
    for g, (name, p, inner) in enumerate(groups):
        middle = (end(g, 0, 0) + end(g, second - 1, 1)) / 2
        branches.append((1, 0.5, middle, f"{p:.3f}", name, on(g)))
        for k, (name2, p2, blind) in enumerate(inner):
            here = (end(g, k, 0) + end(g, k, 1)) / 2
            branches += [(2, middle, here, f"{p2:.3f}", name2, on(g, k)), (3, here, end(g, k, 0), f"{blind:.2f}", "blind", on(g, k, 0)), (3, here, end(g, k, 1), f"{1 - blind:.2f}", "sees", on(g, k, 1))]
    tree(file, branches, titles, "White cats", 5.6)


# Roll a die 100,000 times.
# A small random number generator (Lehmer's, 1951), the same in every language, so that all roll alike.
seeds = list(itertools.accumulate(range(100000), lambda seed, i: seed * 48271 % 2147483647, initial=51))[1:]
rolls = np.array(seeds) * 6 // 2147483647 + 1
ones = np.cumsum(rolls == 1)
convergence = pd.DataFrame({"rolls": [10, 100, 1000, 10000, 100000]})
convergence["ones"] = ones[convergence["rolls"] - 1]
convergence["proportion"] = convergence["ones"] / convergence["rolls"]
for c in convergence.itertuples():
    print(f"after {c.rolls} rolls: {c.ones} ones, {c.proportion:.4f}")
shown = np.r_[1:101, 102:501:2, 510:1501:10, 1550:10001:50, 10100:25001:100, 25250:100001:250]
draw("die_proportion.svg", lambda ax: (ax.semilogx(shown, ones[shown - 1] / shown, color=BLUE, linewidth=1), ax.axhline(1 / 6, linestyle="dashed", color="black", linewidth=1)), xlabel="Number of rolls", ylabel="Proportion of ones")

# Add the probabilities of events.
faces = range(1, 7)
drawn = {"A": {1, 2}, "B": {4, 6}, "D": {2, 3}, "not D": {1, 4, 5, 6}}
# Every face is equally likely, so an event's probability is its share of the faces.
sets = {"A: 1 or 2": drawn["A"], "B: 4 or 6": drawn["B"], "D: 2 or 3": drawn["D"], "A or B": drawn["A"] | drawn["B"], "A or D": drawn["A"] | drawn["D"], "not D": drawn["not D"]}
events = pd.DataFrame({"event": list(sets), "probability": [len(s) / 6 for s in sets.values()]})
for e in events.itertuples():
    print(f"P({e.event}) = {e.probability:.3f}")
tiles("die_events.svg", [(f - 1, row, str(f), BLUE if f in event else "white") for row, event in enumerate(drawn.values()) for f in faces], list(faces), list(drawn), "Face of the die", "", 6, 2.6)
cards = set(itertools.product(["clubs", "diamonds", "hearts", "spades"], [*map(str, range(2, 11)), "J", "Q", "K", "A"]))
diamonds = {c for c in cards if c[0] == "diamonds"}
face_cards = {c for c in cards if c[1] in {"J", "Q", "K"}}
print(f"diamonds {len(diamonds)}, face cards {len(face_cards)}, either {len(diamonds | face_cards)} of {len(cards)}: {len(diamonds | face_cards) / len(cards):.3f}")
def venn(ax):
    for x, colour, name, shift in [(3.8, RED, "Diamonds", -0.4), (6.2, BLUE, "Face cards", 0.4)]:
        ax.add_patch(plt.Circle((x, 3), 2.4, facecolor=(*matplotlib.colors.to_rgb(colour), 0.25), edgecolor=colour))
        ax.text(x + shift, 5.9, name, ha="center")
    for x, part in [(2.8, diamonds - face_cards), (5, diamonds & face_cards), (7.2, face_cards - diamonds)]:
        ax.text(x, 3, len(part), ha="center", va="center")
    ax.set(xlim=(0, 10), ylim=(0, 6.5), aspect="equal")
    ax.axis("off")
draw("cards_venn.svg", venn, 4.8)

# List every outcome of two dice.
total = np.add.outer(np.array(faces), np.array(faces))
sums = pd.Series(total.ravel()).value_counts().sort_index().rename_axis("sum").reset_index(name="ways")
sums["probability"] = sums["ways"] / 36
print(f"not 6 {np.mean(total != 6):.3f}, at least 4 {np.mean(total >= 4):.3f}, at most 10 {np.mean(total <= 10):.3f}, below 12 {np.mean(total < 12):.3f}")
draw("dice_sum.svg", lambda ax: (ax.bar(sums["sum"], sums["probability"], width=0.5, color=BLUE, edgecolor="black"), ax.set_xticks(sums["sum"])), xlabel="Sum of two dice", ylabel="Probability")
print(f"both 1: {np.mean(total == 2):.4f} = 1/36; three dice all 1: {(1 / 6) ** 3:.4f} = 1/216")
tiles("two_dice.svg", [(a - 1, 6 - b, str(a + b), BLUE if a + b == 2 else PALE if a == 1 else GREY) for a in faces for b in faces], list(faces), list(faces)[::-1], "First die", "Second die", 4, 3.8)

# Describe birth weights with a distribution.
# Births in the United States in 2010 by weight, from table 23 of the CDC's report on that year.
births = pd.DataFrame({"grams": ["499 or less", "500-999", "1000-1499", "1500-1999", "2000-2499", "2500-2999", "3000-3499", "3500-3999", "4000-4499", "4500-4999", "5000-8165", "Not stated"],
                       "babies": [5980, 22015, 29846, 63427, 204295, 744181, 1566755, 1055004, 262997, 36706, 4216, 3964]})
births["probability"] = births["babies"] / births["babies"].sum()
print(f"{births['babies'].sum()} births; P(2500 to 4999 g) {births['probability'][5:10].sum():.3f}, P(under 1000 g) {births['probability'][:2].sum():.4f}")
draw("birth_weights.svg", lambda ax: ax.bar(births["grams"], births["probability"], color=BLUE, edgecolor="black"), 11, xlabel="Birth weight (g)", ylabel="Probability")

# Measure areas under a density curve.
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    heights = rdata.read_rda("data/fdicHistograms.rda")
# Bins of 0.5 cm, gathered into bins of 2.5 cm.
edges = np.arange(115, 212.5, 2.5)
adults = np.histogram(np.asarray(heights["br"])[1:] - 0.25, edges, weights=np.asarray(heights["counts"]))[0].astype(int)
density = adults / adults.sum() / 2.5
tall = (edges[:-1] >= 180) & (edges[:-1] < 185)
print(f"{adults.sum()} adults; 180 to 185 cm: {' + '.join(map(str, adults[tall]))} = {adults[tall].sum() / adults.sum():.4f}")
curve_x, curve_y = np.asarray(heights["dens"]["x"]), np.asarray(heights["dens"]["y"])
part_x = np.r_[180, curve_x[(curve_x > 180) & (curve_x < 185)], 185]
part_y = np.interp(part_x, curve_x, curve_y)
# The area under the curve between two heights, in thin trapezoids.
tall_share = np.trapezoid(part_y, part_x)
print(f"area under the curve: all {np.trapezoid(curve_y, curve_x):.3f}, 180 to 185 cm {tall_share:.4f}, elsewhere {1 - tall_share:.4f}")
print(f"three adults all between 180 and 185 cm {tall_share ** 3:.4f}, none of them {(1 - tall_share) ** 3:.3f}")
middles = edges[:-1] + 1.25
draw("heights_density.svg", lambda ax: (ax.bar(middles, density, 2.5, color=PALE, edgecolor="white"), ax.plot(curve_x, curve_y, color="black")), 5.6, 3.4, "Height (cm)", "Density")
draw("heights_histogram_shaded.svg", lambda ax: ax.bar(middles, adults, 2.5, color=np.where(tall, BLUE, PALE), edgecolor="white"), 5.6, 3.4, "Height (cm)", "Adults")
draw("heights_density_shaded.svg", lambda ax: (ax.fill_between(curve_x, curve_y, color=PALE, linewidth=0), ax.fill_between(part_x, part_y, color=BLUE, linewidth=0), ax.plot(curve_x, curve_y, color="black")), 5.6, 3.4, "Height (cm)", "Density")

# Multiply independent events.
print(f"150 drug tests, at least one false positive: {1 - (1 - 0.012) ** 150:.3f}; two tests both wrong: {0.012 * 0.008:.6f}")
carriers = cross("+-", "+-")
print(f"two CF carriers: affected {share_of(carriers, '- -')}, carrier {share_of(carriers, '+ -')}; affected father, carrier mother: {share_of(cross('+-', '--'), '- -')}")
ab = cross("AB", "AB")
print(f"two AB parents: group A {share_of(ab, 'A A')}, two children with group A {share_of(ab, 'A A') ** 2}")
print(f"hearts and ace {1 / 4 * 1 / 13:.4f}, ace of hearts {1 / 52:.4f}: independent")
square(carriers, ["+", "-"], "- -", ["Copy from the father", "Copy from the mother"], "cf_inheritance.svg")
square(ab, ["A", "B"], "A A", ["Allele from the father", "Allele from the mother"], "abo_inheritance.svg")

# Condition on age.
# Thousands of people in the United States in 2012, as the book gives them.
by_age = pd.DataFrame({"age": ["under 20", "20 to 44", "45 to 64", "over 64"], "diabetes": [200, 4300, 13400, 11200], "none": [86664, 98724, 68526, 30306]})
everyone = by_age[["diabetes", "none"]].to_numpy().sum()
by_age["joint"] = by_age["diabetes"] / everyone
by_age["marginal"] = (by_age["diabetes"] + by_age["none"]) / everyone
by_age["given_age"] = by_age["joint"] / by_age["marginal"]
by_age["given_diabetes"] = by_age["diabetes"] / by_age["diabetes"].sum()
print(f"P(diabetes) {by_age['joint'].sum():.3f}")
for d in by_age.itertuples():
    print(f"{d.age}: P(age and diabetes) {d.joint:.3f}, P(age) {d.marginal:.3f}, P(diabetes | age) {d.given_age:.3f}, P(age | diabetes) {d.given_diabetes:.3f}")
print(f"P(20 or older | diabetes) {1 - by_age['given_diabetes'][0]:.3f}")
print(f"P(hypertension and male) {0.18 * 0.5:.3f}, if independent {0.15 * 0.5:.3f}")

# Turn a test around with Bayes' theorem.
tests = pd.DataFrame({"test": ["mammogram", "trisomy 21"], "prevalence": [0.0035, 1 / 800], "sensitivity": [0.89, 0.98], "specificity": [0.93, 0.995]})
ill_positive, well_positive = tests["sensitivity"] * tests["prevalence"], (1 - tests["specificity"]) * (1 - tests["prevalence"])
ill_negative, well_negative = (1 - tests["sensitivity"]) * tests["prevalence"], tests["specificity"] * (1 - tests["prevalence"])
tests["ppv"] = ill_positive / (ill_positive + well_positive)
tests["npv"] = well_negative / (well_negative + ill_negative)
for t in tests.itertuples():
    print(f"{t.test}: PPV {t.ppv:.4f}, NPV {t.npv:.6f}")
women = 100000
ill = women * 0.0035
true_positive, false_positive = ill * 0.89, (women - ill) * 0.07
print(f"of {women} women {true_positive:.1f} true and {false_positive:.1f} false positives: {true_positive / (true_positive + false_positive):.4f}")
tree("mammogram_tree.svg", [(1, 0.5, 0.75, "0.0035", "cancer", PLAIN), (1, 0.5, 0.25, "0.9965", "no cancer", PLAIN), (2, 0.75, 0.9, "0.89", "positive 0.00312", GREEN), (2, 0.75, 0.6, "0.11", "negative 0.00038", PLAIN),
                            (2, 0.25, 0.4, "0.07", "positive 0.06976", GREEN), (2, 0.25, 0.1, "0.93", "negative 0.92675", PLAIN)], ["", "Cancer status", "Mammogram"], "Women", 3.6)

# Case study: deaf and blind white cats.
# P(eyes), P(deaf | eyes) and P(blind | deaf, eyes) for 0, 1 and 2 blue eyes; a hearing cat is blind with 0.10.
share, deaf, blind_deaf = np.array([0.6, 0.3, 0.1]), np.array([0.19, 0.4, 0.73]), np.array([0.2, 0.4, 0.2])
p_deaf = (share * deaf).sum()
p_deaf_blind = (share * deaf * blind_deaf).sum()
p_blind = p_deaf_blind + 0.1 * (1 - p_deaf)
print(f"P(deaf) {p_deaf:.3f}, P(blind | deaf) {p_deaf_blind / p_deaf:.3f}, P(blind) {p_blind:.3f}")
blind = share * (deaf * blind_deaf + (1 - deaf) * 0.1)
eyes = pd.DataFrame({"blue_eyes": [0, 1, 2], "share": share, "given_deaf": share * deaf / p_deaf, "given_hearing": share * (1 - deaf) / (1 - p_deaf), "given_blind": blind / p_blind, "given_seeing": (share - blind) / (1 - p_blind)})
for e in eyes.itertuples():
    print(f"{e.blue_eyes} blue eyes: {e.share:.2f} of all, {e.given_deaf:.3f} of the deaf, {e.given_blind:.3f} of the blind, {e.given_seeing:.3f} of the seeing")
named_eyes = ["no blue eye", "one blue eye", "two blue eyes"]
by_hearing = [("deaf", p_deaf, list(zip(named_eyes, eyes["given_deaf"], blind_deaf))), ("hears", 1 - p_deaf, [(n, p, 0.1) for n, p in zip(named_eyes, eyes["given_hearing"])])]
by_eyes = [(n, s, [("deaf", d, b), ("hears", 1 - d, 0.1)]) for n, s, d, b in zip(named_eyes, share, deaf, blind_deaf)]
cat_tree(by_hearing, ["", "Hearing", "Eyes", "Sight"], [(0, 2, 0), (1, 2, 0)], GREEN, "cat_tree_hearing.svg")
cat_tree(by_eyes, ["", "Eyes", "Hearing", "Sight"], [(2, 0, 0), (2, 1, 0)], GREEN, "cat_tree_eyes.svg")
cat_tree(by_eyes, ["", "Eyes", "Hearing", "Sight"], [(1, 0, 1), (1, 1, 1)], RED, "cat_tree_seeing.svg")

# Save the results.
for table, file in [(convergence, "die.csv"), (events, "events.csv"), (sums, "dice.csv"), (births, "births.csv"), (by_age, "diabetes.csv"), (tests, "tests.csv"), (eyes, "cats.csv")]:
    table.to_csv(file, index=False)
print("saved 7 tables and 15 plots")
