"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import re

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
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


def scatter(rows, x, y, file):
    fig, ax = figure()
    ax.scatter(rows[x], rows[y], color="black", s=14)
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


# What moves with the dust in London's air?
air = pd.read_csv("data/CS5-pm2_5.csv")
rng = np.random.default_rng(1)
fig, ax = figure()
places = [own["pm2_5"] for _, own in air.groupby("location")]
ax.boxplot(places, tick_labels=["inner", "outer"])
for k, v in enumerate(places, 1):
    ax.scatter(k + rng.uniform(-0.1, 0.1, len(v)), v, color="black", alpha=0.3, s=14)
ax.set(xlabel="location", ylabel="pm2_5")
save(fig, "air_box.svg")
fig, ax = figure()
for color, (name, own) in zip(DARK, air.groupby("location")):
    ax.scatter(own["wind_m_s"], own["pm2_5"], color=color, s=14, label=name)
ax.set(xlabel="wind_m_s", ylabel="pm2_5")
ax.legend(title="location")
save(fig, "air_wind.svg")
print(air.corr(numeric_only=True))

# Which terms does the full model need?
full = smf.ols("pm2_5 ~ avg_temp + location + rain_mm + wind_m_s + wind_m_s:location", air).fit()
full_steps = steps("full", "pm2_5", ["avg_temp", "location", "rain_mm", "wind_m_s", "location:wind_m_s"], air)
print(full_steps)

# Without the rain
smaller = smf.ols("pm2_5 ~ avg_temp + location + wind_m_s + location:wind_m_s", air).fit()
print(smaller.params)
diagnose(smaller, "air_diagnostics.svg")
lines(air, "wind_m_s", "pm2_5", "location", smf.ols("pm2_5 ~ location * wind_m_s", air).fit(), "air_lines.svg")

# Which simple models are inside it?
added = smf.ols("pm2_5 ~ avg_temp + location + wind_m_s", air).fit()
wind = smf.ols("pm2_5 ~ wind_m_s", air).fit()
place = smf.ols("pm2_5 ~ location", air).fit()
lines(air, "wind_m_s", "pm2_5", "location", smf.ols("pm2_5 ~ location + wind_m_s", air).fit(), "air_parallel.svg")
print(air.groupby("location")["pm2_5"].mean(), smf.ols("pm2_5 ~ 1", air).fit().params)

# How much wood is in a tree?
trees = pd.read_csv("data/CS5-Trees.csv")
scatter(trees, "girth", "volume", "trees_girth.svg")
scatter(trees, "height", "volume", "trees_height.svg")
wood = smf.ols("volume ~ height * girth", trees).fit()
wood_added = smf.ols("volume ~ height + girth", trees).fit()
diagnose(wood, "trees_diagnostics.svg")
diagnose(wood_added, "trees_added_diagnostics.svg")
# The rows in the order of R, which leaves the terms where the formula puts them.
coefficients = pd.concat([
    of_model("full", full).iloc[[0, 2, 1, 3, 4, 5]].replace("full: wind_m_s:locationouter", "full: locationouter:wind_m_s"), of_model("without rain", smaller).iloc[[0, 2, 1, 3, 4]],
    of_model("added", added).iloc[[0, 2, 1, 3]], of_model("wind alone", wind), of_model("location alone", place), of_model("trees, full", wood), of_model("trees, added", wood_added),
    of_model("trees, height", smf.ols("volume ~ height", trees).fit()), of_model("trees, girth", smf.ols("volume ~ girth", trees).fit())])
coefficients.to_csv("coefficients.csv", index=False)
pd.concat([full_steps, steps("trees", "volume", ["height", "girth", "height:girth"], trees)]).to_csv("anova.csv", index=False)
print(coefficients)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
