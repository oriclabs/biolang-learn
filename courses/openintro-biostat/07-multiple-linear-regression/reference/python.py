"""The lesson in statsmodels, scipy, pandas and matplotlib, written by us: the same models, tables
and plots, with matplotlib's own look. Run from the lesson's folder, with data/ beside it."""
import math
import re

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rdata
import statsmodels.formula.api as smf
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


def cloud(ax, x, y, colour=BLUE, size=30):
    ax.scatter(x, y, color=colour, alpha=0.5, s=size, linewidths=0)


def boxes(groups, labels, xlabel, ylabel, file):
    def plot(ax):
        ax.boxplot(groups, tick_labels=labels, widths=0.5, patch_artist=True, boxprops={"facecolor": "#C6DEE9"}, medianprops={"color": "black"})
    draw(file, plot, xlabel, ylabel, 4.8, 3.4)


def panels(sets, columns, file, width=7, height=3):
    """Several plots in one figure. Each panel is a function that draws one of them."""
    fig, axes = plt.subplots(math.ceil(len(sets) / columns), columns, figsize=(width, height), layout="constrained")
    for ax, panel in zip(np.ravel(axes), sets):
        panel(ax)
    fig.savefig(file)
    plt.close(fig)


def dots(title, x, y, line=None, dashed=None, marked=None):
    """Points, the marked ones in red, and a line."""
    def panel(ax):
        cloud(ax, x, y, BLUE if marked is None else np.where(marked, RED, BLUE), 14)
        if line is not None:
            ends = np.array([np.min(x), np.max(x)])
            ax.plot(ends, line[0] + line[1] * ends, color="black", linewidth=1)
        if dashed is not None:
            ax.axhline(dashed, color="black", linestyle="--", linewidth=1)
        ax.set_title(title, fontsize=10)
    return panel


def histogram(title, values, low, step, count, density=False):
    """R's bins hold their right edge and numpy's their left: a value on an edge moves just below it."""
    def panel(ax):
        breaks = low + step * np.arange(count + 1)
        inside = np.where(np.isin(values, breaks[1:]), np.nextafter(np.asarray(values, float), -np.inf), values)
        ax.hist(inside, bins=breaks, density=density, color=BLUE, edgecolor="black")
        if density:
            x = np.linspace(breaks[0], breaks[-1], 101)
            ax.plot(x, norm.pdf(x, 0, np.std(values, ddof=1)), color="black", linewidth=1)
        ax.set_title(title, fontsize=10)
    return panel


def bars(values, low, step, count):
    """A histogram of residuals with the normal curve of the same SD."""
    return histogram("Histogram of the residuals", values, low, step, count, True)


def quantiles(values):
    """A normal probability plot, with the line through the quartiles."""
    ordered = np.sort(values)
    low, high = np.quantile(ordered, [0.25, 0.75])
    slope = (high - low) / (2 * norm.ppf(0.75))
    return dots("Normal probability plot", norm.ppf((np.arange(len(ordered)) + 0.5) / len(ordered)), ordered, (low + slope * norm.ppf(0.75), slope))


def by_prediction(f):
    return dots("Residuals by prediction", f.model.fittedvalues, f.model.resid, dashed=0)


def matrix(rows, size, file):
    axes = pd.plotting.scatter_matrix(rows, figsize=(size, size), color=BLUE, alpha=0.5, s=20, hist_kwds={"color": BLUE, "edgecolor": "black"})
    axes[0, 0].figure.savefig(file)
    plt.close("all")

# See why age matters.
schools = ["Primary", "LowerSecond", "HigherSecond", "Univ"]
prevend = pd.read_csv("data/prevend.samp.csv")
prevend = prevend.assign(Statin=pd.Categorical.from_codes(prevend.Statin, ["NonUser", "User"]), Education_code=prevend.Education, Education=pd.Categorical.from_codes(prevend.Education, schools), CVD=pd.Categorical.from_codes(prevend.CVD, ["Absent", "Present"]))
def statin_age_rfft(ax):
    cloud(ax, prevend.Age, prevend.RFFT, np.where(prevend.Statin == "User", RED, BLUE))
    for age in range(40, 90, 10):
        ax.axvline(age, color="black", linestyle="--", linewidth=1)
draw("statin_age_rfft.svg", statin_age_rfft, "Age (years)", "RFFT score")
uses = ["NonUser", "User"]
boxes([prevend.Age[prevend.Statin == use] for use in uses], uses, "Statin use", "Age (years)", "statin_age.svg")
for use in uses:
    print(f"{use}: {(prevend.Statin == use).sum()} people, median age {prevend.Age[prevend.Statin == use].median():.0f}")

# Adjust for age.
class Fit:
    """A linear model, a row for each coefficient with its 95% interval, and a row for the whole model."""
    def __init__(self, what, formula, rows):
        self.what, self.model = what, smf.ols(formula, rows).fit()
        m = self.model
        ends = m.conf_int()
        # Categories are called as R calls them: Diabetes[T.Yes] is DiabetesYes.
        names = [re.sub(r"\[T\.(.*?)\]", r"\1", name).replace("Intercept", "(Intercept)") for name in m.params.index]
        self.b = m.params.to_numpy()
        self.of = dict(zip(names, self.b))
        self.terms = [{"what": f"{what}: {name}", "estimate": m.params.iloc[i], "std_error": m.bse.iloc[i], "t": m.tvalues.iloc[i], "p": m.pvalues.iloc[i], "lower": ends.iloc[i, 0], "upper": ends.iloc[i, 1]} for i, name in enumerate(names)]
        self.row = {"what": what, "n": int(m.nobs), "coefficients": len(names), "r_squared": m.rsquared, "adj_r_squared": m.rsquared_adj, "residual_sd": math.sqrt(m.mse_resid), "f": m.fvalue, "df": int(m.df_resid), "p": m.f_pvalue}
def tell(f):
    print(f"{f.what}: n {f.row['n']}, R2 {f.row['r_squared']:.4f}, adjusted {f.row['adj_r_squared']:.4f}")
    for t in f.terms:
        print(f"    {t['what'].split(': ')[-1]}: {t['estimate']:.4f}, standard error {t['std_error']:.4f}, p = {t['p']:.1e}")
statin = Fit("RFFT by statin", "RFFT ~ Statin", prevend)
with_age = Fit("RFFT by statin and age", "RFFT ~ Statin + Age", prevend)
for f in [statin, with_age]:
    tell(f)
panels([histogram("RFFT scores", prevend.RFFT, 0, 10, 15), dots("RFFT by statin use (0 no, 1 yes)", prevend.Statin.cat.codes, prevend.RFFT, statin.b)], 2, "rfft_statin.svg")
b = with_age.b
print(f"aged 67: {b[0] + 67 * b[2]:.2f} without statins, {b[0] + b[1] + 67 * b[2]:.2f} with; ten years more: {10 * b[2]:.2f}")

# Check the residuals.
def by_age(ax):
    cloud(ax, prevend.Age, with_age.model.resid)
    ax.axhline(0, color="black", linestyle="--", linewidth=1)
draw("statin_age_residuals.svg", by_age, "Age (years)", "Residual")
def checks(f):
    return [by_prediction(f), quantiles(f.model.resid)]
panels(checks(with_age), 2, "statin_age_checks.svg")
support = pd.read_csv("data/dds.discr.csv").query("ethnicity in ['Hispanic', 'White not Hispanic']")
spending = Fit("support by ethnicity and age", "expenditures ~ ethnicity + age", support)
tell(spending)
panels(checks(spending), 2, "support_checks.svg")

# Count what each predictor adds.
def shares(f):
    left = np.var(f.model.resid) / np.var(f.model.model.endog)
    n, df = f.row["n"], f.row["df"]
    print(f"{f.what}: R2 = 1 - {left:.4f} = {1 - left:.4f}, adjusted 1 - {left:.4f} x {n - 1}/{df} = {1 - left * (n - 1) / df:.4f}")
for f in [statin, with_age]:
    shares(f)

# Test the model and predict with it.
gender = Fit("RFFT by statin and gender", "RFFT ~ Statin + Gender", prevend)
tell(gender)
b = gender.b
print(f"means of the four groups: {b[0]:.2f}, {b[0] + b[2]:.2f}, {b[0] + b[1]:.2f}, {sum(b):.2f}")
print(f"{with_age.what}: F = {with_age.row['f']:.1f} on 2 and {with_age.row['df']} degrees of freedom, p = {with_age.row['p']:.1e}")
def guess(what, f, **new):
    """The prediction for one new row, with the interval of the mean of such rows and of the row itself."""
    p = f.model.get_prediction(pd.DataFrame([new])).summary_frame().iloc[0]
    print(f"{what}: {p['mean']:.2f}, mean {p.mean_ci_lower:.2f} to {p.mean_ci_upper:.2f}, new {p.obs_ci_lower:.2f} to {p.obs_ci_upper:.2f}")
    return {"what": what, "predicted": p["mean"], "se_mean": p.mean_se, "mean_lower": p.mean_ci_lower, "mean_upper": p.mean_ci_upper, "new_lower": p.obs_ci_lower, "new_upper": p.obs_ci_upper}
user67 = guess("RFFT of a statin user of 67", with_age, Statin="User", Age=67)

# Give each category its own number.
school_scores = [prevend.RFFT[prevend.Education == s] for s in schools]
boxes(school_scores, schools, "Education", "RFFT score", "education_rfft.svg")
education = Fit("RFFT by education", "RFFT ~ Education", prevend)
as_number = Fit("RFFT by education as a number", "RFFT ~ Education_code", prevend)
for f in [education, as_number]:
    tell(f)
print("mean scores:", ", ".join(f"{np.mean(g):.2f}" for g in school_scores))
print("from the number:", ", ".join(f"{as_number.b[0] + i * as_number.b[1]:.2f}" for i in range(4)))

# Adjust for more than age.
full = Fit("RFFT by statin, age, education and CVD", "RFFT ~ Statin + Age + Education + CVD", prevend)
tell(full)
panels(checks(full), 2, "rfft_full_checks.svg")

# Let the slopes differ.
nhanes = pd.read_csv("data/nhanes.samp.adult.500.csv").dropna(subset=["TotChol"])
together = Fit("cholesterol by age and diabetes", "TotChol ~ Age + Diabetes", nhanes)
crossed = Fit("cholesterol by age x diabetes", "TotChol ~ Age * Diabetes", nhanes)
for f in [together, crossed]:
    tell(f)
def two_lines(title, f, extra):
    start, slope, shift = f.of["(Intercept)"], f.of["Age"], f.of["DiabetesYes"]
    print(f"{title}: {start:.2f} + {slope:.4f} age without diabetes, {start + shift:.2f} + {slope + extra:.4f} age with")
    def panel(ax):
        dots(title, nhanes.Age, nhanes.TotChol, marked=nhanes.Diabetes == "Yes")(ax)
        ends = np.array([nhanes.Age.min(), nhanes.Age.max()])
        ax.plot(ends, start + slope * ends, color=BLUE, linewidth=2)
        ax.plot(ends, start + shift + (slope + extra) * ends, color=RED, linewidth=2)
    return panel
panels([two_lines("One slope for both", together, 0), two_lines("A slope for each", crossed, crossed.of["Age:DiabetesYes"])], 2, "cholesterol_lines.svg", 7, 3.2)
def cholesterol_residuals(ax):
    cloud(ax, crossed.model.fittedvalues, crossed.model.resid)
    ax.axhline(0, color="black", linestyle="--", linewidth=1)
draw("cholesterol_residuals.svg", cholesterol_residuals, "Predicted cholesterol (mmol/L)", "Residual")
panels([bars(crossed.model.resid, -3, 0.5, 15), quantiles(crossed.model.resid)], 2, "cholesterol_normal.svg")

# Explore before you model.
levels = ["light", "less than average", "average", "moderately heavy", "heavy"]
birds = pd.read_csv("data/forest.birds.csv")
birds = birds.assign(grazing=pd.Categorical(birds["grazing.intensity"], levels), log_area=np.log(birds["patch.area"]), log_nearest=np.log(birds["dist.nearest"]), log_larger=np.log(birds["dist.larger"]), log_isolation=np.log(birds["yrs.isolation"]))
birds["grazing_code"] = birds.grazing.cat.codes + 1
birds["grazed"] = pd.Categorical(np.where(birds.grazing == "heavy", "heavy", "not heavy"), ["not heavy", "heavy"])
print(f"{len(birds)} patches: abundance {birds.abundance.min()} to {birds.abundance.max()}, median {birds.abundance.median():.2f}, mean {birds.abundance.mean():.2f}")
draw("birds_abundance.svg", histogram("", birds.abundance, 0, 5, 8), "Birds per count", "Patches")
boxes([birds.abundance], ["56 patches"], "", "Birds per count", "birds_box.svg")
panels([histogram("Area (hectares)", birds["patch.area"], 0, 200, 9), histogram("Altitude (m)", birds.altitude, 50, 25, 9), histogram("Distance to the nearest patch", birds["dist.nearest"], 0, 200, 8),
    histogram("Distance to a larger patch", birds["dist.larger"], 0, 500, 9), histogram("Years of isolation", birds["yrs.isolation"], 0, 10, 10), histogram("Grazing, 1 light to 5 heavy", birds.grazing_code, 0.5, 1, 5)], 3, "birds_predictors.svg", 7.2, 4.4)
panels([histogram("log area", birds.log_area, -3, 1, 11), histogram("log distance to the nearest", birds.log_nearest, 3, 0.5, 9), histogram("log distance to a larger", birds.log_larger, 3, 0.5, 11), histogram("log years of isolation", birds.log_isolation, 1.5, 0.5, 7)], 2, "birds_logs.svg", 7, 4.4)
numbers = ["abundance", "log_area", "log_nearest", "log_larger", "altitude", "log_isolation"]
matrix(birds[numbers + ["grazing_code"]], 8, "birds_matrix.svg")
correlations = birds[numbers].corr()
for a in numbers:
    print(f"{a}: {' '.join(f'{r:.2f}' for r in correlations[a])}")

# Choose a model.
choices = [Fit(what, "abundance ~ " + predictors, birds) for what, predictors in [
    ("birds, first model", "log_area + altitude + log_isolation + grazing"),
    ("birds, without altitude", "log_area + log_isolation + grazing"),
    ("birds, without isolation", "log_area + altitude + grazing"),
    ("birds, area and grazing", "log_area + grazing"),
    ("birds, and distance to the nearest", "log_area + grazing + log_nearest"),
    ("birds, and distance to a larger", "log_area + grazing + log_larger"),
    ("birds, and both distances", "log_area + grazing + log_nearest + log_larger"),
    ("birds, area and heavy grazing", "log_area + grazed"),
    ("birds, area x heavy grazing", "log_area * grazed"),
    ("birds, every predictor", "log_area + log_nearest + log_larger + altitude + log_isolation + grazing")]]
for f in choices:
    print(f"{f.what}: R2 {f.row['r_squared']:.3f}, adjusted {f.row['adj_r_squared']:.3f}")
chosen = choices[7]
for f in [choices[0], choices[3], chosen, choices[9]]:
    tell(f)

# Check the model you chose.
left = chosen.model.resid
panels([bars(left, -20, 5, 8), quantiles(left)], 2, "birds_normal.svg")
panels([by_prediction(chosen), dots("Residuals by log area", birds.log_area, left, dashed=0, marked=birds.grazed == "heavy")], 2, "birds_residuals.svg")
boxes([left[birds.grazed == g] for g in ["not heavy", "heavy"]], ["not heavy", "heavy"], "Grazing", "Residual", "birds_residual_boxes.svg")
panels(checks(choices[9]), 2, "birds_full_checks.svg")

# Find the ANOVA inside the model.
test = stats.f_oneway(*school_scores)
print(f"ANOVA: F = {test.statistic:.4f} on 3 and {len(prevend) - 4}, p = {test.pvalue:.1e}")
print(f"regression: F = {education.row['f']:.4f} on {education.row['coefficients'] - 1} and {education.row['df']}, p = {education.row['p']:.1e}")

# Practise on weights, days and trees.
babies = pd.read_csv("data/babies.csv").dropna().reset_index(drop=True)
two = Fit("birth weight by smoking and first birth", "bwt ~ smoke + parity", pd.read_csv("data/babies.csv"))
six = Fit("birth weight by six predictors", "bwt ~ gestation + parity + age + height + weight + smoke", babies)
for f in [two, six]:
    tell(f)
off = six.model.resid
print(f"first baby: residual {off[0]:.2f}; variances {off.var():.2f} and {babies.bwt.var():.2f}")
def without(f, outcome, every, rows):
    return [Fit(f"{f.what}, without {gone}", f"{outcome} ~ {' + '.join(p for p in every if p != gone)}", rows) for gone in every]
fewer = without(six, "bwt", ["gestation", "parity", "age", "height", "weight", "smoke"], babies)
def by_column(title, column):
    return dots(title, babies[column], off, dashed=0)
panels([histogram("Histogram of the residuals", off, -60, 10, 12), by_prediction(six), dots("In order of collection", np.arange(1, len(off) + 1), off, dashed=0), by_column("By gestation (days)", "gestation"),
    by_column("By first birth", "parity"), by_column("By height (in)", "height"), by_column("By weight (lb)", "weight"), by_column("By smoking", "smoke")], 4, "babies_checks.svg", 8.6, 4.4)
boxes([babies.bwt[babies.parity == i] for i in (0, 1)], ["not first born", "first born"], "", "Birth weight (oz)", "babies_birth.svg")
boxes([babies.bwt[babies.smoke == i] for i in (0, 1)], ["nonsmoker", "smoker"], "", "Birth weight (oz)", "babies_smoke.svg")
matrix(babies[["bwt", "gestation", "age", "height", "weight"]], 7, "babies_matrix.svg")
small = rdata.read_rda("data/low_bwt.Rdata")["low.bwt"].reset_index(drop=True)
toxemia = Fit("low birth weight by toxemia", "birthwt ~ toxemia", small)
toxemia_age = Fit("low birth weight by toxemia and gestation", "birthwt ~ toxemia + gestage", small)
for f in [toxemia, toxemia_age]:
    tell(f)
panels([dots("Residuals by gestation (weeks)", small.gestage, toxemia_age.model.resid, dashed=0)] + checks(toxemia_age), 3, "toxemia_checks.svg", 7.8, 2.8)
absent = pd.read_csv("data/absenteeism.csv")
days = Fit("days absent by background, sex and learner", "days ~ eth + sex + lrn", absent)
fewer_days = without(days, "days", ["eth", "sex", "lrn"], absent)
trees = Fit("volume of cherry trees", "volume ~ height + diam", pd.read_csv("data/cherry.csv"))
grades = Fit("grades of students", "gpa ~ studyweek + sleepnight + out + gender", pd.read_csv("data/gpa.csv"))
for f in [days, trees, grades]:
    tell(f)
for f in fewer + fewer_days:
    print(f"{f.what}: adjusted R2 {f.row['adj_r_squared']:.4f}")
tree = trees.b @ [1, 79, 11.3]
print(f"tree of 79 ft and 11.3 in: predicted {tree:.2f}, residual {24.2 - tree:.2f}")

# Practise on categories and slopes.
prison = pd.read_csv("data/prison.csv")
treated = pd.concat([pd.DataFrame({"treatment": t, "pre": prison[f"pre_trt{i}"], "post": prison[f"post_trt{i}"]}) for i, t in [(1, "Therapeutic"), (2, "Neutral"), (3, "Absent")]], ignore_index=True).assign(change=lambda t: t.pre - t.post)
adults = pd.read_csv("data/nhanes.samp.adult.500.csv")
adults["Education"] = pd.Categorical(adults.Education, ["8th Grade", "9 - 11th Grade", "High School", "Some College", "College Grad"])
models = [Fit("prison, change by treatment", "change ~ treatment", treated),
    Fit("prison, after by before and treatment", "post ~ pre + treatment", treated),
    Fit("prison, after by before x treatment", "post ~ pre * treatment", treated),
    Fit("poverty by education", "Poverty ~ Education", adults),
    Fit("RFFT by statin x age", "RFFT ~ Statin * Age", prevend)]
china = rdata.read_rda("data/antibiotics_2010.Rdata")["antibiotics.2010"]
antibiotics = Fit("antibiotics by metropolitan area x degree", "consumption ~ metro * edu", china)
for f in models + [antibiotics]:
    tell(f)
def by(title, column):
    return dots(title, china[column], china.consumption)
panels([by("By % women", "female"), by("By life expectancy (years)", "lifeexp"), by("By % illiterate", "illiteracy"), by("By 1,000 people per km²", "popdensity")], 2, "antibiotics.svg", 7, 4.8)
predictions = [user67, guess("birth weight with toxemia at 31 weeks (g)", toxemia_age, toxemia="Yes", gestage=31),
    guess("volume of a tree of 79 ft and 11.3 in", trees, height=79, diam=11.3),
    guess("poverty ratio with high school", models[3], Education="High School"),
    guess("after 73 before, without a tape", models[1], pre=73, treatment="Absent"),
    guess("antibiotics, metropolitan, 10% with a degree", antibiotics, metro="Yes", edu=10)]

every = [statin, with_age, spending, gender, education, as_number, full, together, crossed] + choices + [two, six] + fewer + [toxemia, toxemia_age, days] + fewer_days + [trees, grades] + models + [antibiotics]
pd.DataFrame([f.row for f in every]).to_csv("models.csv", index=False)
pd.DataFrame([t for f in every for t in f.terms]).to_csv("coefficients.csv", index=False)
pd.DataFrame(predictions).to_csv("predictions.csv", index=False)
correlations.rename_axis("what").reset_index().to_csv("correlations.csv", index=False)
