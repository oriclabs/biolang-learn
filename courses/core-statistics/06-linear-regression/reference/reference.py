"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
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


def steps(what, model):
    """The table of R's anova(): each term after the ones before it."""
    a = sm.stats.anova_lm(model, typ=1).reset_index()
    terms = a["index"].str.replace(r"C\((\w+)\)", r"\1", regex=True).replace("Residual", "Residuals")
    return pd.DataFrame({"term": f"{what}: " + terms, "df": a["df"], "sum_sq": a["sum_sq"], "mean_sq": a["mean_sq"], "f_value": a["F"], "p_value": a["PR(>F)"]})


def scatter(rows, x, y, file, model=None):
    fig, ax = figure()
    ax.scatter(rows[x], rows[y], color="black", s=14)
    if model is not None:
        ends = np.array([rows[x].min(), rows[x].max()])
        ax.plot(ends, model.params.iloc[0] + model.params.iloc[1] * ends, color="#3366FF", linewidth=2)
    ax.set(xlabel=x, ylabel=y)
    save(fig, file)


def of_model(what, m):
    return {"model": what, "intercept": m.params.iloc[0], "slope": m.params.iloc[1], "error": m.bse.iloc[1], "r_squared": m.rsquared, "adjusted": m.rsquared_adj}


# Do assaults and murders go together?
arrests = pd.read_csv("data/CS3-usarrests.csv")
scatter(arrests, "assault", "murder", "arrests.svg")

# Does a straight line fit?
model = smf.ols("murder ~ assault", arrests).fit()
diagnose(model, "arrests_diagnostics.svg")

# What is the line, and is its slope real?
print(model.summary())
print(steps("arrests", model))
print(model.get_prediction(pd.DataFrame({"assault": [100, 200, 300]})).summary_frame())
scatter(arrests, "assault", "murder", "arrests_line.svg", model)

# Do people live shorter where murder is common?
states = pd.read_csv("data/CS3-statedata.csv")
life = smf.ols("life_exp ~ murder", states).fit()
scatter(states, "murder", "life_exp", "life_line.svg", life)
diagnose(life, "life_diagnostics.svg")
print(steps("life expectancy", life))

# Do cold states have more graduates?
frost = smf.ols("hs_grad ~ frost", states).fit()
scatter(states, "frost", "hs_grad", "frost_line.svg", frost)
diagnose(frost, "frost_diagnostics.svg")
models = pd.DataFrame([of_model("murder ~ assault", model), of_model("life_exp ~ murder", life), of_model("hs_grad ~ frost", frost)])
models.to_csv("models.csv", index=False)
print(models)
pd.concat([steps("arrests", model), steps("life expectancy", life), steps("graduates", frost)]).to_csv("anova.csv", index=False)
of = model.get_influence()
points = pd.DataFrame({"state": arrests["state"], "fitted": model.fittedvalues, "residual": model.resid, "leverage": of.hat_matrix_diag,
                       "std_residual": of.resid_studentized_internal, "cook_distance": of.cooks_distance[0]})
points = points.sort_values("cook_distance", ascending=False).head(5)
points.to_csv("influence.csv", index=False)
print(points)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
