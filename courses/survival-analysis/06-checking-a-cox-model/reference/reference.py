"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.nonparametric.smoothers_lowess import lowess

plt.rcParams.update({"svg.hashsalt": "learn", "svg.fonttype": "none"})
COLORS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]


def save(fig, file):
    fig.savefig(file)
    plt.close(fig)


def figure(width=4.8, height=3.4, **options):
    return plt.subplots(figsize=(width, height), layout="constrained", **options)


def steps_of(rows, group="group", time="time", event="event"):
    """The Kaplan-Meier curve of each group, a row for each time, with the range that R draws."""
    out = []
    for name, own in rows.groupby(group):
        k = own.groupby(time)[event].agg(events="sum", count="size").reset_index().rename(columns={time: "time"})
        k["at_risk"] = len(own) - k["count"].cumsum() + k["count"]
        k["censored"] = k["count"] - k["events"]
        k["survival"] = (1 - k["events"] / k["at_risk"]).cumprod()
        with np.errstate(divide="ignore", invalid="ignore"):
            error = np.sqrt((k["events"] / (k["at_risk"] * (k["at_risk"] - k["events"]))).cumsum())
            k["std_error"] = k["survival"] * error
            k["lower"] = k["survival"] * np.exp(-1.959963984540054 * error)
            k["upper"] = np.minimum(1, k["survival"] * np.exp(1.959963984540054 * error))
        k.insert(0, "group", name)
        out.append(k)
    return pd.concat(out)[["group", "time", "at_risk", "events", "censored", "survival", "std_error", "lower", "upper"]]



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


def null_residuals(time, event):
    """The martingale residuals without any predictor: events seen less events expected by then."""
    time, event = np.asarray(time), np.asarray(event)
    out = np.empty(len(time))
    hazard = 0.0
    for t in np.unique(time):
        risk, now = (time >= t).sum(), ((time == t) & (event == 1)).sum()
        parts = [1 / (risk - k) for k in range(now)]
        leaving = hazard + sum(parts)
        # Those with the event at one time share it, by Efron's rule.
        dying = hazard + sum((1 - k / now) * p for k, p in enumerate(parts))
        out[(time == t) & (event == 0)] = -leaving
        out[(time == t) & (event == 1)] = 1 - dying
        hazard = leaving
    return out


def scatter(x, y, xlabel, ylabel, zero, file):
    """Points with a smooth trend through them."""
    fig, ax = figure()
    ax.scatter(x, y, color="black", s=14)
    if zero:
        ax.axhline(0, color="red", linestyle="--")
    trend = lowess(y, x)
    ax.plot(trend[:, 0], trend[:, 1], color="blue")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    save(fig, file)


def loglog(rows, group, name, file):
    """log(-log(survival)) against the logarithm of time: parallel steps speak for proportional hazards."""
    k = steps_of(rows, group=group)
    k = k[(k["survival"] > 0) & (k["survival"] < 1)]
    fig, ax = figure()
    for g, own in k.groupby("group"):
        ax.step(own["time"], np.log(-np.log(own["survival"])), where="post", label=g, linewidth=1)
    if k["group"].nunique() < 9:
        ax.legend(title=name)
    ax.set(xscale="log", xlabel="time", ylabel="log(-log(survival))")
    save(fig, file)


WITHOUT = "martingale residual without predictors"


def judge(name, m):
    ratio = 2 * (m.llf - m.model.loglike(np.zeros(len(m.params))))
    c, error = concordance(m.model.endog, m.model.status, m.model.exog @ m.params)
    return {"model": name, "n": len(m.model.endog), "concordance": c, "concordance_error": error, "likelihood_ratio": ratio, "p": stats.chi2.sf(ratio, len(m.params))}


stays = pd.read_csv("data/hospital_stays.csv").assign(event=lambda d: d["discharged"])

# How often does the model get the order right?
age = cox("age", stays)
print(judge("age", age))

# Is the effect of age a straight line?
scatter(stays["age"], null_residuals(stays["time"], stays["event"]), "age", WITHOUT, False, "linear_age.svg")

# Do the curves of the groups keep their distance?
loglog(stays, "surgery", "surgery", "parallel_surgery.svg")
loglog(stays[stays["age"] % 5 == 0], "age", "age", "parallel_age.svg")

# Does the effect of age change with time?
at, residual, _ = by_event(stays["time"], stays["event"], stays["age"], age.params)
scatter(at, residual[:, 0], "days", "Schoenfeld residual of age", True, "steady_age.svg")

# Is there a test for that?
print("statsmodels has none; see the R program")

# Which model of the lung cancer patients is best?
lung = pd.read_csv("data/lung.csv")
lung = lung.assign(dead=lung["status"] - 1, weight_loss=lung["wt.loss"])
lung["event"] = lung["dead"]
weighed = lung.dropna(subset=["weight_loss"])
both = cox("age + weight_loss", weighed)
judged = pd.DataFrame([judge("age", cox("age", lung)), judge("weight", cox("weight_loss", weighed)), judge("both", both)])
print(judged)

# What do its residuals say?
scatter(lung["age"], null_residuals(lung["time"], lung["event"]), "age", WITHOUT, False, "linear_lung_age.svg")
scatter(weighed["weight_loss"], null_residuals(weighed["time"], weighed["event"]), "weight loss", WITHOUT, False, "linear_lung_weight.svg")
at, of_both, _ = by_event(weighed["time"], weighed["event"], weighed[["age", "weight_loss"]], both.params)
scatter(at, of_both[:, 0], "days", "Schoenfeld residual of age", True, "steady_lung_age.svg")
scatter(at, of_both[:, 1], "days", "Schoenfeld residual of the weight loss", True, "steady_lung_weight.svg")
judged.to_csv("models.csv", index=False)
every = {"stay: age": residual[:, 0], "lung: age": of_both[:, 0], "lung: weight loss": of_both[:, 1]}
pd.DataFrame([{"what": k, "mean": v.mean(), "largest": v.max()} for k, v in every.items()]).to_csv("residuals.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
