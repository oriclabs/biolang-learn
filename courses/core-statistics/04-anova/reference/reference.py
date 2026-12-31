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


def groups(rows, by, value):
    return {name: g[value].to_numpy() for name, g in rows.groupby(by)}


def pairs(what, g):
    names, t = list(g), stats.tukey_hsd(*g.values())
    ci = t.confidence_interval()
    return [{"pair": f"{what}: {names[b]} - {names[a]}", "difference": t.statistic[b, a], "lower": ci.low[b, a], "upper": ci.high[b, a], "p": t.pvalue[b, a]} for a, b in ((0, 1), (0, 2), (1, 2))]


# How fast do the birds feed on three kinds of shore?
birds = pd.read_csv("data/CS2-oystercatcher-feeding.csv")
summary = birds.groupby("site")["feeding"].agg(n="size", mean="mean", sd="std", median="median").reset_index()
summary.to_csv("summary.csv", index=False)
print(summary)
boxes(birds, "site", "feeding", "birds_box.svg")

# Are the residuals normal?
lm_birds = smf.ols("feeding ~ C(site)", birds).fit()
print(stats.shapiro(lm_birds.resid))

# Do the groups spread equally?
print(stats.bartlett(*groups(birds, "site", "feeding").values()))

# What do four pictures say?
diagnose(lm_birds, "birds_diagnostics.svg")

# Does the shore make a difference?
print(steps("birds", lm_birds))

# Which groups differ?
made_up = pd.read_csv("data/CS2-tukey.csv")
boxes(made_up, "group", "response", "tukey_box.svg")
lm_made_up = smf.ols("response ~ C(group)", made_up).fit()
made_up_pairs = pairs("made-up data", groups(made_up, "group", "response"))
print(pd.DataFrame(made_up_pairs))

# Does the food change a lobster's weight?
lobsters = pd.read_csv("data/CS2-lobsters.csv")
boxes(lobsters, "diet", "weight", "lobsters_box.svg")
lm_lobsters = smf.ols("weight ~ C(diet)", lobsters).fit()
diagnose(lm_lobsters, "lobsters_diagnostics.svg")
pd.concat([steps("birds", lm_birds), steps("made-up data", lm_made_up), steps("lobsters", lm_lobsters)]).to_csv("anova.csv", index=False)
print(steps("lobsters", lm_lobsters))
pd.DataFrame(made_up_pairs + pairs("lobsters", groups(lobsters, "diet", "weight"))).to_csv("pairs.csv", index=False)
rows = []
for what, model, g in (("birds", lm_birds, groups(birds, "site", "feeding")), ("lobsters", lm_lobsters, groups(lobsters, "diet", "weight"))):
    rows += [(f"{what}: Shapiro-Wilk, {name}", *stats.shapiro(v)) for name, v in g.items()]
    rows += [(f"{what}: Shapiro-Wilk, residuals", *stats.shapiro(model.resid)), (f"{what}: Bartlett", *stats.bartlett(*g.values()))]
tests = pd.DataFrame(rows, columns=["test", "statistic", "p"])
tests.to_csv("checks.csv", index=False)
print(tests)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
