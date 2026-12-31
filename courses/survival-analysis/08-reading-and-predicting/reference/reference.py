"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def cox(formula, rows, time="time", event="event"):
    """Cox's model with Efron's rule for ties, as in R."""
    return PHReg.from_formula(f"{time} ~ {formula}", rows, status=rows[event].values, ties="efron").fit(method="newton", tol=1e-12, disp=0)


def concordance(time, event, score):
    """The share of pairs whose order the score foretells, with its error from leaving out one subject at a time."""
    time, event, score = map(np.asarray, (time, event, score))
    first = (event[:, None] == 1) & ((time[:, None] < time[None, :]) | ((time[:, None] == time[None, :]) & (event[None, :] == 0)))
    agrees = np.where(first, (score[:, None] > score[None, :]) + 0.5 * np.isclose(score[:, None], score[None, :], atol=1e-12), 0.0)
    c = agrees.sum() / first.sum()
    of_each = agrees.sum(0) + agrees.sum(1) - c * (first.sum(0) + first.sum(1))
    return c, np.sqrt((of_each**2).sum()) / first.sum()



def by_event(time, event, x=None, b=None):
    """At each time with events, by Efron's rule: the residuals of Schoenfeld and the growth of the baseline hazard."""
    time, event = np.asarray(time), np.asarray(event)
    x = np.zeros((len(time), 1)) if x is None else np.asarray(x, dtype=float).reshape(len(time), -1)
    w = np.exp(x @ (np.zeros(x.shape[1]) if b is None else np.asarray(b)))
    when, residuals, growth = [], [], []
    for t in np.unique(time[event == 1]):
        risk, now = time >= t, (time == t) & (event == 1)
        d = now.sum()
        rest = [w[risk].sum() - k / d * w[now].sum() for k in range(d)]
        mean = sum(((w[risk, None] * x[risk]).sum(0) - k / d * (w[now, None] * x[now]).sum(0)) / rest[k] for k in range(d)) / d
        when += [t] * d
        residuals += list(x[now] - mean)
        growth.append((t, sum(1 / r for r in rest)))
    return np.array(when), np.array(residuals), np.array(growth)



def curve_of(m, x_new):
    """The survival that a model expects for one new row of its predictors: times, and the curve from 1 down."""
    growth = by_event(m.model.endog, m.model.status, m.model.exog, m.params)[2]
    return np.concatenate([[0], growth[:, 0]]), np.exp(-np.concatenate([[0], growth[:, 1].cumsum()]) * np.exp(np.dot(x_new, m.params)))


def expected(m, rows, names, legend, xlabel, ylabel, file):
    fig, ax = figure()
    for color, name, x_new in zip(["#eb6834", "#1baf7a", "#2a78d6"], names, rows):
        t, s = curve_of(m, x_new)
        ax.step(np.append(t, m.model.endog.max()), np.append(s, s[-1]), where="post", color=color, label=name)
    ax.axhline(0.5, color="#666666", linestyle="--", linewidth=1)
    ax.legend(title=legend)
    ax.set(xlabel=xlabel, ylabel=ylabel, ylim=(0, 1.02))
    save(fig, file)


def compared(m, x_new):
    """The hazard compared with a subject at the mean of each measurement and at 0 of each column of zeros and ones, as R compares it."""
    x = np.asarray(m.model.exog)
    marks = np.isin(x, (-1, 0, 1)).all(axis=0)
    return np.exp((np.asarray(x_new) - np.where(marks, 0, x.mean(axis=0))) @ m.params)


# How do you read each hazard ratio?
stays = pd.read_csv("data/hospital_stays.csv")
m = cox("age + surgery + weekend_admission + age:surgery", stays, event="discharged")
b = m.params
print(100 * (np.exp(b) - 1))

# What does surgery do in a model with an interaction?
ages = np.array([0, 40, 60, 80])
at_ages = np.exp(b[1] + b[3] * ages)
print(at_ages)

# How good is the model as a whole?
ratio = 2 * (m.llf - m.model.loglike(np.zeros(4)))
print(ratio, stats.chi2.sf(ratio, 4), concordance(stays["time"], stays["discharged"], m.model.exog @ b))

# How risky is a new patient compared with others?
new = np.array([[50, 1, 1, 50], [70, 1, 0, 70], [90, 0, 1, 0]])
who = ["50, surgery", "70, surgery", "90, no surgery"]
risks = compared(m, new)
print(risks)

# How likely is it that they are still there?
for name, x_new in zip(who, new):
    t, s = curve_of(m, x_new)
    print(name, [s[t <= day][-1] for day in (20, 40, 60)], "half are home after", t[s <= 0.5][0])
expected(m, new, who, "patient", "days", "still in hospital", "patients.svg")

# When do two new eggs hatch?
eggs = pd.read_csv("data/chicks.csv")
hatch = cox("temperature + mass + parent_experience", eggs, event="hatched")
print(hatch.summary())
order = [[*m_new] for m_new in ([0, 16, 56], [1, 12, 50])]  # first-time parents, temperature, mass
print(hatch.model.exog_names)
order = [[dict(zip(("parent", "temperature", "mass"), o))[n.split("_")[0]] for n in hatch.model.exog_names] for o in order]
for x_new in order:
    t, s = curve_of(hatch, x_new)
    print("half have hatched after", t[s <= 0.5][0], "days")
expected(hatch, order, ["experienced, 16 degrees", "first-time, 12 degrees"], "egg", "days", "not hatched", "eggs.svg")
print(eggs[["temperature", "mass"]].agg(["min", "max"]))

# Does the discount work better on laptops?
visits = pd.read_csv("data/website_purchases.csv")
bought = cox("device * discount", visits, event="purchased").params
offers = np.exp([-bought[1], -bought[1] - bought[2]])
print(offers)
names = [f"stay: {n}" for n in m.model.exog_names] + [f"surgery at {a}" for a in ages] + ["discount, desktop", "discount, mobile"]
pd.DataFrame({"what": names, "ratio": np.concatenate([np.exp(b), at_ages, offers])}).to_csv("ratios.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
