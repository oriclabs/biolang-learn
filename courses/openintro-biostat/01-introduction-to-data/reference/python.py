"""The lesson in pandas and matplotlib, written by us: rdata reads the book's R data files, and
the plots are matplotlib's own. Run from the lesson's folder, with data/ beside it."""
import warnings

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
from scipy.stats import gaussian_kde, norm

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"
BLUE, RED, GREEN, PALE = "#569BBD", "#F05133", "#4C721D", "#C6DEE9"


def read(name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return rdata.read_rda(f"data/{name}.rda")[name]


def draw(file, plot, width=6, height=4, xlabel="", ylabel=""):
    fig, ax = plt.subplots(figsize=(width, height), layout="constrained")
    plot(ax)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)


def histogram(values, label, breaks, file):
    draw(file, lambda ax: ax.hist(right_closed(values, breaks), bins=breaks, color=BLUE, edgecolor="black"), height=3.2, xlabel=label, ylabel="Frequency")


def right_closed(values, breaks):
    """R's bins hold their right edge and numpy's their left: a value on an edge moves just below it."""
    values = np.asarray(values, dtype=float)
    return np.where(np.isin(values, breaks[1:]), np.nextafter(values, -np.inf), values)


def bars(counts, label, file, width=6, ylabel="Frequency"):
    draw(file, lambda ax: ax.bar([str(k) for k in counts.index], counts.values, color=BLUE, edgecolor="black"), width=width, height=3.2, xlabel=label, ylabel=ylabel)


def points(x, y, xlabel, ylabel, file):
    draw(file, lambda ax: ax.scatter(x, y, s=16, color=BLUE, alpha=0.6), height=3.3, xlabel=xlabel, ylabel=ylabel)


def stacked(table, colours, ylabel, file):
    """One bar for each row of the table, its columns from the top down."""
    def plot(ax):
        base = np.zeros(len(table))
        for name, colour in list(zip(table.columns, colours))[::-1]:
            ax.bar([str(k) for k in table.index], table[name], bottom=base, color=colour, edgecolor="black", label=name)
            base = base + table[name].to_numpy()
        ax.legend(reverse=True, loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
    draw(file, plot, ylabel=ylabel)


def boxes(groups, xlabel, ylabel, file, width=6, height=4):
    draw(file, lambda ax: ax.boxplot(list(groups.values()), tick_labels=list(groups), patch_artist=True, widths=0.7,
                                     boxprops={"facecolor": PALE}, medianprops={"color": "black", "linewidth": 2}),
         width=width, height=height, xlabel=xlabel, ylabel=ylabel)


def split(data, by, value, levels):
    return {str(level): data.loc[data[by] == level, value].dropna() for level in levels}


def measures(scenario, v):
    return {"scenario": scenario, "n": len(v), "median": v.median(), "iqr": v.quantile(0.75) - v.quantile(0.25), "mean": v.mean(), "sd": v.std()}


def dots(ax):
    ax.scatter(volume, np.zeros(len(volume)), s=16, color=BLUE, alpha=0.4)
    ax.axvline(volume.mean(), color=RED)
    ax.set_yticks([])


def bell(n, centre, sd):
    return norm.ppf((np.arange(n) + 0.5) / n, centre, sd)


def r(x, y):
    return np.corrcoef(x, y)[0, 1]


def bandwidth(x):
    """R's bw.nrd0: 0.9 times the smaller of the standard deviation and IQR/1.34, times n^-1/5."""
    return 0.9 * min(x.std(), (x.quantile(0.75) - x.quantile(0.25)) / 1.34) * len(x) ** -0.2


def curves(ax):
    grid = np.linspace(famuss["ndrm.ch"].min(), famuss["ndrm.ch"].max(), 512)
    for (name, v), colour in zip(changes.items(), [BLUE, GREEN, RED]):
        ax.plot(grid, gaussian_kde(v, bandwidth(v) / v.std())(grid), color=colour, label=name)
    ax.legend(frameon=False)


def counted(column, levels):
    return column.astype(str).value_counts().reindex(levels, fill_value=0)


# Did eating peanuts early prevent the allergy?
leap = read("LEAP")
results = pd.crosstab(leap["treatment.group"], leap["overall.V60.outcome"])
risks = results["FAIL OFC"] / results.sum(axis=1)
for group in results.index:
    print(f"{group}: {results.loc[group, 'FAIL OFC']} of {results.loc[group].sum()} failed, {risks[group]:.3f}")
print(f"difference {risks.iloc[0] - risks.iloc[1]:.3f}, relative risk {risks.iloc[0] / risks.iloc[1]:.2f}")
results = results[["PASS OFC", "FAIL OFC"]]
stacked(results, [BLUE, RED], "Children", "leap_counts.svg")
stacked(results.div(results.sum(axis=1), axis=0), [BLUE, RED], "Proportion", "leap_proportions.svg")

# Look at a data matrix.
frog = read("frog")
print(f"clutches {len(frog)} variables {frog.shape[1]}: {' '.join(frog.columns)}")
print(f"clutches without the mother's size {frog['body.size'].isna().sum()}")

# Measure the centre and the spread.
volume = frog["clutch.volume"]
clutches = pd.DataFrame([measures("all clutches", volume), measures("without the four largest", volume.sort_values()[:-4])])
for s in clutches.itertuples():
    print(f"{s.scenario}: median {s.median:.1f} IQR {s.iqr:.1f} mean {s.mean:.1f} SD {s.sd:.1f}")
draw("clutch_dots.svg", dots, height=2, xlabel="Clutch volume (mm³)")

# See the shape of a distribution.
binned = pd.cut(volume, range(0, 2801, 200)).value_counts(sort=False)
print("clutches of 0-200, 200-400, 400-600, 600-800:", *binned[:4])
histogram(volume, "Clutch volume (mm³)", np.arange(0, 2801, 200), "clutch_histogram.svg")
upper = volume.quantile(0.75) + 1.5 * clutches["iqr"][0]
print(f"whiskers may reach {upper:.1f}; {(volume > upper).sum()} clutches lie beyond")
boxes({"clutches": volume}, "", "Clutch volume (mm³)", "clutch_boxplot.svg", width=4)
# One, two and three peaks, from evenly spaced quantiles of normal curves.
shapes = {"unimodal": bell(60, 10, 3), "bimodal": np.r_[bell(30, 6, 1.5), bell(40, 16, 2)],
          "multimodal": np.r_[bell(25, 3, 1), bell(35, 11, 1), bell(40, 18, 1.4)]}
fig, axes = plt.subplots(1, 3, figsize=(6, 2.6), layout="constrained", sharey=True)
for ax, (name, values) in zip(axes, shapes.items()):
    ax.hist(values, bins=np.arange(0, 25, 2), color=BLUE, edgecolor="black")
    ax.set_title(name)
axes[0].set_ylabel("Frequency")
fig.savefig("shapes.svg")
plt.close(fig)
famuss = read("famuss")
histogram(famuss["height"], "Height (in)", np.arange(56, 81, 2), "height_histogram.svg")
boxes({"people": famuss["height"]}, "", "Height (in)", "height_boxplot.svg", width=4)

# Transform skewed data.
countries = read("wdi.2011")
income, life = np.log(countries["gdp.per.capita"]), np.log(countries["life.expect"])
histogram(countries["gdp.per.capita"], "Income per person (USD)", np.arange(0, 180001, 20000), "income_histogram.svg")
histogram(income, "Income per person (log USD)", np.arange(5, 12.6, 0.5), "income_log_histogram.svg")
centre, spread = income.mean(), income.std()
print(f"log income: mean {centre:.2f} SD {spread:.2f}; one SD either side is ${np.exp(centre - spread):.0f} to ${np.exp(centre + spread):.0f}")
one, two = [(abs(income - centre) <= k * spread).mean() for k in (1, 2)]
print(f"countries within one SD {one:.2f}, within two {two:.2f}")

# Summarize a categorical variable.
GENOTYPE = "actn3.r577x"
kinds = famuss[GENOTYPE].astype(str).value_counts().sort_index()
print(", ".join(f"{g} {n} ({n / len(famuss):.3f})" for g, n in kinds.items()))
bars(kinds, "Genotype", "genotype_counts.svg")
bars(kinds / len(famuss), "Genotype", "genotype_proportions.svg", ylabel="Proportion")

# Compare two numerical variables.
measured = frog.dropna(subset=["body.size"])
points(measured["body.size"], measured["clutch.volume"], "Mother's body size (cm)", "Clutch volume (mm³)", "volume_by_size.svg")
adults = read("nhanes.samp.adult.500").dropna(subset=["Height", "Weight", "BMI"])
points(adults["Height"], adults["Weight"], "Height (cm)", "Weight (kg)", "weight_by_height.svg")
points(adults["Height"], adults["BMI"], "Height (cm)", "BMI", "bmi_by_height.svg")
points(countries["gdp.per.capita"], countries["life.expect"], "Income per person (USD)", "Life expectancy (years)", "life_by_income.svg")
points(income, life, "Income per person (log USD)", "Life expectancy (log years)", "life_by_income_log.svg")
points([1, 2, 3], [5, 4, 0], "x", "y", "three_points.svg")
correlations = pd.DataFrame([("x and y of three points", r([1, 2, 3], [5, 4, 0])),
                             ("clutch volume and body size", r(measured["body.size"], measured["clutch.volume"])),
                             ("weight and height", r(adults["Height"], adults["Weight"])),
                             ("BMI and height", r(adults["Height"], adults["BMI"])),
                             ("log life expectancy and log income", r(income, life))], columns=["pair", "r"])
for p in correlations.itertuples():
    print(f"r of {p.pair} {p.r:.2f}")
# Eight clouds of points: the same x, and noise that is spread evenly but in mixed order.
across = (np.arange(50) + 0.5) / 50
noise = norm.ppf((np.arange(50) * 0.6180339887498949 + 0.5) % 1)
clouds = []
fig, axes = plt.subplots(2, 4, figsize=(6, 4), layout="constrained", sharex=True, sharey=True)
for ax, (slope, size) in zip(axes.flat, [(s, n) for s in (1, -1) for n in (2, 0.45, 0.12, 0)]):
    y = slope * across + size * noise
    clouds.append(f"r = {r(across, y):.2f}")
    ax.scatter(across, (y - y.mean()) / y.std(ddof=1), s=10, color=BLUE, alpha=0.6)
    ax.set_title(clouds[-1], fontsize=9)
fig.savefig("correlations.svg")
plt.close(fig)
print("clouds", ", ".join(clouds))

# Compare two categorical variables.
counts = pd.crosstab(famuss["race"].astype(str), famuss[GENOTYPE].astype(str))
people = counts.sum(axis=1)
shares = counts.div(people, axis=0)
genotypes = counts.assign(people=people, CC_share=shares["CC"], CT_share=shares["CT"], TT_share=shares["TT"]).rename_axis("race").reset_index()
for g in genotypes.itertuples():
    print(f"{g.race}: CC {g.CC_share:.3f} CT {g.CT_share:.3f} TT {g.TT_share:.3f} of {g.people}")
RACES = ["#F4DC00", RED, BLUE, GREEN, "#8A8A8A"]
stacked(counts.T, RACES, "People", "genotype_race.svg")
stacked(counts.T.div(counts.sum(), axis=0), RACES, "Proportion", "genotype_race_share.svg")
stacked(counts, [BLUE, GREEN, RED], "People", "race_genotype.svg")
stacked(shares, [BLUE, GREEN, RED], "Proportion", "race_genotype_share.svg")

# Compare a number across groups.
changes = split(famuss, GENOTYPE, "ndrm.ch", kinds.index)
boxes(changes, "Genotype", "Change in non-dominant arm strength (%)", "strength_by_genotype.svg")
draw("strength_curves.svg", curves, xlabel="Change in non-dominant arm strength (%)", ylabel="Density")
print(", ".join(f"{g} median change {v.median():.1f}%" for g, v in changes.items()))
frog["site"] = frog["altitude"].astype(str).str.replace(",", "").astype(float).astype(int)
boxes(split(frog, "site", "clutch.volume", sorted(frog["site"].unique())), "Altitude (m)", "Clutch volume (mm³)", "volume_by_altitude.svg")

# Case study: were disability funds shared unfairly?
dds = read("dds.discr")
COHORTS = ["0-5", "6-12", "13-17", "18-21", "22-50", "51+"]
spent = dds["expenditures"]
print("expenditures: quartiles", *[f"{spent.quantile(q):.0f}" for q in (0.25, 0.5, 0.75)])
histogram(spent, "Expenditures (USD)", np.arange(0, 80001, 5000), "dds_expenditures.svg")
histogram(dds["age"], "Age (years)", np.arange(0, 101, 10), "dds_age.svg")
bars(counted(dds["age.cohort"], COHORTS), "Age (years)", "dds_cohorts.svg")
ethnicities = sorted(dds["ethnicity"].astype(str).unique())
bars(counted(dds["ethnicity"], ethnicities), "", "dds_ethnicity.svg", width=10)
bars(counted(dds["gender"], ["Female", "Male"]), "Gender", "dds_gender.svg")
SPENT = "Expenditures (USD)"
boxes(split(dds, "age.cohort", "expenditures", COHORTS), "Age (years)", SPENT, "dds_by_age.svg")
boxes(split(dds, "ethnicity", "expenditures", ethnicities), "", SPENT, "dds_by_ethnicity.svg", width=10)
boxes(split(dds, "gender", "expenditures", ["Female", "Male"]), "Gender", SPENT, "dds_by_gender.svg")
hispanic, white = dds[dds["ethnicity"] == "Hispanic"], dds[dds["ethnicity"] == "White not Hispanic"]
boxes({"Hispanic": hispanic["expenditures"], "White not Hispanic": white["expenditures"]}, "Ethnicity", SPENT, "dds_two_groups.svg")
print(f"mean expenditures: Hispanic {hispanic['expenditures'].mean():.0f}, White not Hispanic {white['expenditures'].mean():.0f}")
bars(counted(hispanic["age.cohort"], COHORTS), "Age (years)", "dds_hispanic_cohorts.svg")
bars(counted(white["age.cohort"], COHORTS), "Age (years)", "dds_white_cohorts.svg")
rows = []
for cohort in COHORTS:
    h, w = [d.loc[d["age.cohort"] == cohort, "expenditures"] for d in (hispanic, white)]
    rows.append((cohort, len(h), len(w), h.mean(), w.mean(), w.mean() - h.mean()))
expenditures = pd.DataFrame(rows, columns=["cohort", "hispanic", "white", "hispanic_mean", "white_mean", "difference"])
for c in expenditures.itertuples():
    print(f"{c.cohort}: {c.hispanic} and {c.white} people, mean {c.hispanic_mean:.0f} and {c.white_mean:.0f}, difference {c.difference:.0f}")

# Case study: which leukemia does a patient have?
DIFFERENCE = "Difference in mean expression (AML - ALL)"
small = read("golub.small")
aml = small["cancer"] == "aml"
small_gaps = small.loc[aml, list("ABCDEFGHIJ")].mean() - small.loc[~aml, list("ABCDEFGHIJ")].mean()
print("difference in means, AML less ALL:", ", ".join(f"{g} {d:.0f}" for g, d in small_gaps.items()))
histogram(small_gaps, DIFFERENCE, np.arange(-4000, 10001, 2000), "small_histogram.svg")
boxes({"genes": small_gaps}, "", DIFFERENCE, "small_boxplot.svg", width=4)
training = read("golub.train")
aml = training["cancer"] == "aml"
expression = training.iloc[:, 6:]
aml_mean, all_mean = expression[aml].mean(), expression[~aml].mean()
gaps = aml_mean - all_mean
low, high = gaps.quantile(0.25), gaps.quantile(0.75)
reach = 1.5 * (high - low)
print(f"{len(gaps)} genes, {aml.sum()} AML of {len(training)} patients; {((gaps < low - reach) | (gaps > high + reach)).sum()} outliers")
histogram(gaps, DIFFERENCE, np.arange(-12000, 20001, 1000), "genes_histogram.svg")
boxes({"genes": gaps}, "", DIFFERENCE, "genes_boxplot.svg", width=4, height=5.2)
# The five genes furthest up and the five furthest down each cast a vote.
ranked = gaps.sort_values(ascending=False).index
voters = list(ranked[:5]) + list(ranked[:-6:-1])
midpoint = (aml_mean + all_mean) / 2
for g in voters:
    print(f"{g} AML {aml_mean[g]:.0f} ALL {all_mean[g]:.0f} midpoint {midpoint[g]:.0f}")
patients = read("golub.test")
rows = []
for i, (_, p) in enumerate(patients.iterrows(), 1):
    value = p[voters].astype(float)
    # A vote goes to the nearer mean, and weighs as much as the patient's distance from the midpoint.
    for_aml = (value - aml_mean[voters]).abs() < (value - all_mean[voters]).abs()
    weight = (value - midpoint[voters]).abs()
    votes = weight[for_aml].sum(), weight[~for_aml].sum()
    rows.append((i, str(p["cancer"]), *votes, "aml" if votes[0] > votes[1] else "all"))
leukemia = pd.DataFrame(rows, columns=["patient", "actual", "aml_votes", "all_votes", "prediction"])
for p in leukemia.itertuples():
    print(f"patient {p.patient}: votes AML {p.aml_votes:.0f} ALL {p.all_votes:.0f}, predicted {p.prediction}, actual {p.actual}")

# Case study: which plant answers the cold more strongly?
genes = read("arenosa")
means = pd.DataFrame({name: genes[[f"{group}.{k}" for k in (1, 2, 3)]].mean(axis=1)
                      for name, group in [("KA NV", "ka.nv"), ("KA V", "ka.v"), ("TBG NV", "tbg.nv"), ("TBG V", "tbg.v")]})
boxes({c: means[c] for c in means}, "", "Transcripts", "cold_expression.svg")
boxes({c: np.log(means.loc[means[c] > 0, c]) for c in means}, "", "Transcripts (log)", "cold_expression_log.svg")
# How many times the cold changes a gene, on a log2 scale: 1 is twice as much.
kept = means[means["KA NV"] > 0]
answers = {"TBG": np.log2(kept["TBG V"] / kept["TBG NV"]), "KA": np.log2(kept["KA V"] / kept["KA NV"])}
print(f"{len(means)} genes, {len(means) - len(kept)} without a KA ratio")
cold = pd.DataFrame([{"population": p, "median": v.median(), "q1": v.quantile(0.25), "q3": v.quantile(0.75), "max": v.max()} for p, v in answers.items()])
for c in cold.itertuples():
    print(f"{c.population}: median log2 ratio {c.median:.2f}, middle half {c.q1:.2f} to {c.q3:.2f}, largest {c.max:.2f}")
boxes(answers, "", "log2 expression ratio, cold / not", "cold_response.svg")

# Save the results.
for name, table in [("clutches", clutches), ("correlations", correlations), ("genotypes", genotypes), ("expenditures", expenditures), ("leukemia", leukemia), ("cold", cold)]:
    table.to_csv(f"{name}.csv", index=False)
print("saved 6 tables and 44 plots")
