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


def of_model(what, m):
    ends = np.exp(m.conf_int())
    return pd.DataFrame({"term": [f"{what}: {n}" for n in m.model.exog_names], "estimate": m.params, "hazard_ratio": np.exp(m.params), "error": m.bse, "z": m.tvalues, "p": m.pvalues, "lower": ends[:, 0], "upper": ends[:, 1]})


def whole(what, m):
    zero, b, k = np.zeros(len(m.params)), m.params, len(m.params)
    ratio, gradient = 2 * (m.llf - m.model.loglike(zero)), m.model.score(zero)
    c, error = concordance(m.model.endog, m.model.status, m.model.exog @ b)
    return {"model": what, "n": len(m.model.endog), "events": int(m.model.status.sum()), "concordance": c, "concordance_error": error, "likelihood_ratio": ratio, "p": stats.chi2.sf(ratio, k),
            "wald": b @ np.linalg.solve(m.cov_params(), b), "score": gradient @ np.linalg.solve(-m.model.hessian(zero), gradient)}


def as_r(t):
    """Names of levels as R writes them: devicemobile for device[T.mobile]."""
    return t.assign(term=t["term"].str.replace(r"\[T\.([^]]*)\]", r"\1", regex=True))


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


# What do three predictors say together?
stays = pd.read_csv("data/hospital_stays.csv").assign(event=lambda d: d["discharged"])
one = cox("age", stays)
three = cox("age + surgery + weekend_admission", stays)
print(three.summary())

# Does the effect of age depend on surgery?
crossed = cox("age + surgery + weekend_admission + age:surgery", stays)
print(crossed.summary())
gain = 2 * (crossed.llf - three.llf)
print(gain, stats.chi2.sf(gain, 1))

# Are the hazards proportional?
at, residuals, _ = by_event(stays["time"], stays["event"], crossed.model.exog, crossed.params)
scatter(at, residuals[:, 2], "days", "Schoenfeld residual of weekend admission", True, "steady_weekend.svg")
loglog(stays, "weekend_admission", "weekend", "parallel_weekend.svg")

# Does a discount make people buy sooner?
visits = pd.read_csv("data/website_purchases.csv").assign(event=lambda d: d["purchased"])
bought = cox("device * discount", visits)
print(bought.summary())
loglog(visits, "device", "device", "parallel_device.svg")
loglog(visits, "discount", "discount", "parallel_discount.svg")

# When do the penguins hatch?
eggs = pd.read_csv("data/chicks.csv").assign(event=lambda d: d["hatched"])
hatch = cox("temperature + mass + parent_experience", eggs)
print(hatch.summary())
alone = null_residuals(eggs["time"], eggs["event"])
scatter(eggs["temperature"], alone, "temperature", "martingale residual without predictors", False, "linear_temperature.svg")
scatter(eggs["mass"], alone, "mass", "martingale residual without predictors", False, "linear_mass.svg")
as_r(pd.concat([of_model("three", three), of_model("crossed", crossed), of_model("website", bought), of_model("penguins", hatch)])).to_csv("coefficients.csv", index=False)
pd.DataFrame([whole("age", one), whole("three", three), whole("crossed", crossed), whole("website", bought), whole("penguins", hatch)]).to_csv("models.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
