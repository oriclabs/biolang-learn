"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def boxes(rows, x, y, file):
    fig, ax = figure()
    names = sorted(rows[x].unique())
    ax.boxplot([rows.loc[rows[x] == n, y] for n in names], tick_labels=names)
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


def qq_on(ax, values):
    """The sorted values against those of a normal curve, with a line through the quartiles, as R draws it."""
    v = np.sort(values)
    n = len(v)
    a = 3 / 8 if n <= 10 else 1 / 2
    x = stats.norm.ppf((np.arange(1, n + 1) - a) / (n + 1 - 2 * a))
    low, high = np.quantile(v, [0.25, 0.75])
    z = stats.norm.ppf(0.75)
    ax.scatter(x, v, color="black", s=14)
    ax.axline((-z, low), slope=(high - low) / (2 * z), color="blue")
    ax.set(xlabel="theoretical quantiles", ylabel="sample quantiles")


def diagnose(model, file):
    """The four pictures that tell whether a model may be trusted, as ggResidpanel's resid_panel() arranges them."""
    of = model.get_influence()
    fitted, residual, root = model.fittedvalues, model.resid, np.sqrt(np.abs(of.resid_studentized_internal))
    fig, ((a, b), (c, d)) = figure(6.4, 5.2, nrows=2, ncols=2)
    a.scatter(fitted, residual, color="black", s=14)
    a.axhline(0, color="blue")
    a.set(title="Residual plot", xlabel="predicted values", ylabel="residuals")
    qq_on(b, residual)
    b.set_title("Q-Q plot")
    c.scatter(fitted, root, color="black", s=14)
    c.set(title="Location-scale plot", xlabel="predicted values", ylabel="root of |standardized residuals|")
    n = np.arange(1, len(fitted) + 1)
    d.vlines(n, 0, of.cooks_distance[0], color="black", linewidth=1)
    d.scatter(n, of.cooks_distance[0], color="black", s=14)
    d.set(title="Cook's distance", xlabel="observation", ylabel="Cook's distance")
    save(fig, file)


def steps(what, model):
    """The table of R's anova(): each term after the ones before it."""
    a = sm.stats.anova_lm(model, typ=1).reset_index()
    terms = a["index"].str.replace(r"C\((\w+)\)", r"\1", regex=True).replace("Residual", "Residuals")
    return pd.DataFrame({"term": f"{what}: " + terms, "df": a["df"], "sum_sq": a["sum_sq"], "mean_sq": a["mean_sq"], "f_value": a["F"], "p_value": a["PR(>F)"]})


DARK = ["#1B9E77", "#D95F02", "#7570B3"]


def meet(rows, x, y, by, file):
    """The mean of each combination, as dots joined by lines: one line for each level of `by`."""
    fig, ax = figure()
    for color, (name, own) in zip(DARK, rows.groupby(by)):
        means = own.groupby(x)[y].mean()
        ax.plot(means.index.astype(str), means, marker="o", color=color, label=name)
    ax.set(xlabel=x, ylabel=y)
    ax.legend(title=by)
    save(fig, file)


# Who gained weight?
exercise = pd.read_csv("data/CS4-exercise.csv")
boxes(exercise, "sex", "weight", "sex_box.svg")
boxes(exercise, "exercise", "weight", "exercise_box.svg")
fig, ax = figure()
for k, (name, own) in enumerate(exercise.groupby("exercise")):
    drawn = ax.boxplot([g["weight"] for _, g in own.groupby("sex")], positions=[0.8 + 0.4 * k, 1.8 + 0.4 * k], widths=0.35, patch_artist=True, label=name)
    for box in drawn["boxes"]:
        box.set_facecolor(DARK[k])
ax.set_xticks([1, 2], sorted(exercise["sex"].unique()))
ax.set(xlabel="sex", ylabel="weight")
ax.legend(title="exercise")
save(fig, "both_box.svg")

# Do the lines run side by side?
meet(exercise, "sex", "weight", "exercise", "sex_lines.svg")
meet(exercise, "exercise", "weight", "sex", "exercise_lines.svg")

# May the model be trusted?
lm_exercise = smf.ols("weight ~ sex * exercise", exercise).fit()
diagnose(lm_exercise, "exercise_diagnostics.svg")

# What does the table say?
print(steps("exercise", lm_exercise))
print(sm.stats.anova_lm(lm_exercise, typ=2))

# How do plants answer to auxin?
auxin = pd.read_csv("data/CS4-auxin.csv")
boxes(auxin, "genotype", "plant_height", "auxin_box.svg")
meet(auxin, "concentration", "plant_height", "genotype", "auxin_lines.svg")
lm_auxin = smf.ols("plant_height ~ concentration * genotype", auxin).fit()
diagnose(lm_auxin, "auxin_diagnostics.svg")
print(steps("auxin", lm_auxin))

# What do tulips need, water or light?
tulips = pd.read_csv("data/CS4-tulip.csv")
meet(tulips, "shade", "blooms", "water", "tulip_lines.svg")
lm_tulips = smf.ols("blooms ~ C(water) * C(shade)", tulips).fit()
diagnose(lm_tulips, "tulip_diagnostics.svg")
pd.concat([steps("exercise", lm_exercise), steps("auxin", lm_auxin), steps("tulips", lm_tulips)]).to_csv("anova.csv", index=False)
print(steps("tulips", lm_tulips))
means = exercise.pivot_table(index="sex", columns="exercise", values="weight")
means = pd.DataFrame({"sex": means.index, "control": means["control"].to_numpy(), "exercise": means.drop(columns="control").iloc[:, 0].to_numpy()})
means["loss"] = means["control"] - means["exercise"]
means.to_csv("means.csv", index=False)
print(means)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
