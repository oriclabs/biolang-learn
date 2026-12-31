"""The lesson in pandas, scipy, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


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


def judge(what, formula, rows):
    """statsmodels does not count the spread as a parameter, and R does: its AIC is 2 larger."""
    fit = smf.ols(formula, rows).fit()
    n = len(rows)
    one = {"model": f"{what}: {formula.replace(' ', '')}", "parameters": len(fit.params), "aic": fit.aic + 2, "step_aic": fit.aic - n * (np.log(2 * np.pi) + 1)}
    print(one)
    return one


# What decides how many eggs a ladybird lays?
ladybirds = pd.read_csv("data/CS5-Ladybird.csv")
rng = np.random.default_rng(1)
fig, ax = figure()
kinds = {name: own["eggs"] for name, own in ladybirds.groupby("male")}
ax.boxplot(kinds.values(), tick_labels=kinds.keys(), showfliers=False)
for k, v in enumerate(kinds.values(), 1):
    ax.scatter(k + rng.uniform(-0.05, 0.05, len(v)), v, color="black", s=14, zorder=3)
ax.set(xlabel="male", ylabel="eggs")
save(fig, "eggs_box.svg")
lines(ladybirds, "weight", "eggs", "male", smf.ols("eggs ~ weight * male", ladybirds).fit(), "eggs_lines.svg")

# May the interaction go?
models = [judge("ladybirds", f, ladybirds) for f in ("eggs ~ weight * male", "eggs ~ weight + male")]

# May one of the two go?
models += [judge("ladybirds", f, ladybirds) for f in ("eggs ~ male", "eggs ~ weight")]

# May the last one go?
models += [judge("ladybirds", "eggs ~ 1", ladybirds)]
print(smf.ols("eggs ~ weight", ladybirds).fit().params)

# Can the program do it alone?
# statsmodels has no function for it. These are the models that R's step() tries, in its order.
trees = pd.read_csv("data/CS5-Trees.csv")
models += [judge("trees", f, trees) for f in ("volume ~ girth + height + girth:height", "volume ~ girth + height")]
air = pd.read_csv("data/CS5-pm2_5.csv")
both = "wind_m_s + location + wind_m_s:location"
models += [judge("air", f"pm2_5 ~ {f}", air) for f in (
    f"avg_temp + rain_mm + {both}", f"rain_mm + {both}", f"avg_temp + {both}", "avg_temp + rain_mm + wind_m_s + location",
    both, "avg_temp + wind_m_s + location", "wind_m_s + location")]
pd.DataFrame(models).to_csv("models.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
