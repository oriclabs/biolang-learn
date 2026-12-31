"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import re

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.nonparametric.smoothers_lowess import lowess

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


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
    for ax, y in ((a, residual), (c, root)):
        ax.plot(*lowess(y, fitted).T, color="red")
    n = np.arange(1, len(fitted) + 1)
    d.vlines(n, 0, of.cooks_distance[0], color="black", linewidth=1)
    d.scatter(n, of.cooks_distance[0], color="black", s=14)
    d.set(title="Cook's distance", xlabel="observation", ylabel="Cook's distance")
    save(fig, file)


def steps(what, y, terms, rows):
    """The table of R's anova(): what each term adds to the ones before it. The formula package puts words before numbers,
    whatever the order in the formula, so the models are fitted one after the other."""
    models = [smf.ols(f"{y} ~ {' + '.join(['1', *terms[:k]])}", rows).fit() for k in range(len(terms) + 1)]
    last = models[-1]
    out = []
    for term, small, large in zip(terms, models, models[1:]):
        df = small.df_resid - large.df_resid
        f = (small.ssr - large.ssr) / df / last.mse_resid
        out.append((f"{what}: {term}", df, small.ssr - large.ssr, (small.ssr - large.ssr) / df, f, stats.f.sf(f, df, last.df_resid)))
    out.append((f"{what}: Residuals", last.df_resid, last.ssr, last.mse_resid, None, None))
    return pd.DataFrame(out, columns=["term", "df", "sum_sq", "mean_sq", "f_value", "p_value"])


def of_model(what, m):
    """The coefficients under the names that R gives them."""
    names = [re.sub(r"C\((\w+)\)", r"\1", n).replace("[T.", "").replace("]", "").replace("Intercept", "(Intercept)") for n in m.params.index]
    return pd.DataFrame({"term": [f"{what}: {n}" for n in names], "estimate": m.params.to_numpy(), "error": m.bse.to_numpy(), "t": m.tvalues.to_numpy(), "p": m.pvalues.to_numpy()})


DARK = ["#1B9E77", "#D95F02", "#7570B3"]


def lines(rows, x, y, by, model, file):
    """The dots of each group, with the fitted values of a model as lines."""
    fig, ax = figure()
    for color, (name, own) in zip(DARK, rows.assign(fitted=model.fittedvalues).sort_values(x).groupby(by)):
        ax.scatter(own[x], own[y], color=color, s=14, label=name)
        ax.plot(own[x], own["fitted"], color=color)
    ax.set(xlabel=x, ylabel=y)
    ax.legend(title=by)
    save(fig, file)


# How dark is it under the trees?
trees = pd.read_csv("data/CS4-treelight.csv")
fig, ax = figure()
for color, (name, own) in zip(DARK, trees.groupby("species")):
    ax.scatter(own["depth"], own["light"], color=color, s=14, label=name)
ax.set(xlabel="Depth (m)", ylabel="Light intensity (lux)")
ax.legend(title="species")
save(fig, "trees.svg")
crossed = smf.ols("light ~ depth * species", trees).fit()
lines(trees, "depth", "light", "species", crossed, "trees_lines.svg")

# Do the slopes differ?
light = steps("light", "light", ["depth", "species", "depth:species"], trees)
print(light)

# Which two lines describe the trees?
print(smf.ols("light ~ depth", trees[trees["species"] == "Conifer"]).fit().params)
added = smf.ols("light ~ depth + species", trees).fit()
print(added.summary())
trees.assign(fitted=added.fittedvalues, residual=added.resid).head(10)[["id", "species", "light", "fitted", "residual"]].to_csv("fitted.csv", index=False)
lines(trees, "depth", "light", "species", added, "trees_parallel.svg")

# May the model be trusted?
diagnose(added, "trees_diagnostics.svg")

# Does yarrow drive out clover?
# "yield" is a word of the Python language, so a formula needs Q() around it.
clover = pd.read_csv("data/CS4-clover.csv")
yields = smf.ols('Q("yield") ~ yarrow * farm', clover).fit()
lines(clover, "yarrow", "yield", "farm", yields, "clover_lines.svg")
diagnose(yields, "clover_diagnostics.svg")
log_yields = smf.ols('np.log(Q("yield")) ~ yarrow * farm', clover).fit()
diagnose(log_yields, "clover_log_diagnostics.svg")
terms = ["yarrow", "farm", "yarrow:farm"]
tables = pd.concat([light, steps("clover", 'Q("yield")', terms, clover), steps("clover, log", 'np.log(Q("yield"))', terms, clover)])
tables.to_csv("anova.csv", index=False)
print(tables)
pd.concat([of_model("light, crossed", crossed).iloc[[0, 2, 1, 3]], of_model("light, added", added).iloc[[0, 2, 1]]]).to_csv("coefficients.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
