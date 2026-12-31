"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import survdiff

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


def of_model(what, m):
    ends = np.exp(m.conf_int())
    return pd.DataFrame({"term": [f"{what}: {n}" for n in m.model.exog_names], "estimate": m.params, "hazard_ratio": np.exp(m.params), "error": m.bse, "z": m.tvalues, "p": m.pvalues, "lower": ends[:, 0], "upper": ends[:, 1]})


def whole(what, m):
    zero, b, k = np.zeros(len(m.params)), m.params, len(m.params)
    ratio, gradient = 2 * (m.llf - m.model.loglike(zero)), m.model.score(zero)
    c, error = concordance(m.model.endog, m.model.status, m.model.exog @ b)
    return {"model": what, "n": len(m.model.endog), "events": int(m.model.status.sum()), "concordance": c, "concordance_error": error, "likelihood_ratio": ratio, "p": stats.chi2.sf(ratio, k),
            "wald": b @ np.linalg.solve(m.cov_params(), b), "score": gradient @ np.linalg.solve(-m.model.hessian(zero), gradient)}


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


# What is a hazard?
t = np.linspace(0, 20, 101)
fig, (a, b) = figure(8.2, 3.2, ncols=2)
for name, hazard, total in (("constant", np.full(101, 0.1), 0.1 * t), ("falling", 0.4 / (1 + t), 0.4 * np.log(1 + t)), ("rising", 0.02 * t, 0.01 * t**2)):
    a.plot(t, hazard, label=name)
    b.plot(t, np.exp(-total), label=name)
a.set(xlabel="time", ylabel="hazard")
b.set(xlabel="time", ylabel="survival")
b.legend(title="shape")
save(fig, "hazards.svg")

# Does age change the length of the stay?
stays = pd.read_csv("data/hospital_stays.csv")
age = cox("age", stays, event="discharged")
print(age.summary())

# How do you read a hazard ratio?
print(100 * (np.exp(age.params[0] * np.array([1, 10, -10])) - 1))

# Is the model better than none?
print(whole("stay: age", age))

# How do you draw a curve for a number?
ages = stays["age"].quantile([0.25, 0.5, 0.75]).values
expected(age, [[a] for a in ages], [f"{a:.0f}" for a in ages], "age", "days", "still in hospital", "ages.svg")
after = []
for a in ages:
    times, survival = curve_of(age, [a])
    after += [{"who": f"age {a:.0f}, day {day}", "survival": survival[times <= day][-1]} for day in (10, 20)]
print(after)

# Do age and lost weight matter in lung cancer?
lung = pd.read_csv("data/lung.csv")
lung = lung.assign(dead=lung["status"] - 1, weight_loss=lung["wt.loss"])
lung_age = cox("age", lung, event="dead")
weighed = lung.dropna(subset=["weight_loss"])
lung_weight = cox("weight_loss", weighed, event="dead")
lung_both = cox("age + weight_loss", weighed, event="dead")
print(lung_both.summary(), np.exp(5 * lung_age.params), np.exp(5 * lung_weight.params))

# Is this the log-rank test again?
surgery = cox("surgery", stays, event="discharged")
print(survdiff(stays["time"], stays["discharged"], stays["surgery"]), whole("stay: surgery", surgery))
pd.concat([of_model("stay", age), of_model("lung, alone", lung_age), of_model("lung, alone", lung_weight), of_model("lung, both", lung_both), of_model("stay", surgery)]).to_csv("coefficients.csv", index=False)
pd.DataFrame([whole("stay: age", age), whole("lung: age", lung_age), whole("lung: weight", lung_weight), whole("lung: both", lung_both), whole("stay: surgery", surgery)]).to_csv("models.csv", index=False)
pd.DataFrame(after).to_csv("expected.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
