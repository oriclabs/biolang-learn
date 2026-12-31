"""The lesson in pandas, and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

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


def half(times, values):
    """When a curve reaches one half; midway between two steps when it rests exactly there."""
    under = np.flatnonzero(values <= 0.5 + 1e-9)
    if len(under) == 0:
        return np.nan
    i = under[0]
    after = np.flatnonzero(values < 0.5 - 1e-9)
    return (times[i] + times[after[0]]) / 2 if values[i] > 0.5 - 1e-9 and len(after) else times[i]


def medians(rows, **columns):
    k = steps_of(rows, **columns)
    return pd.DataFrame([{"group": g, "n": int(o["at_risk"].iloc[0]), "events": o["events"].sum(), **{to: half(o["time"].values, o[of].values) for to, of in (("median", "survival"), ("lower", "lower"), ("upper", "upper"))}} for g, o in k.groupby("group")])


# What does such data look like?
stays = pd.read_csv("data/hospital_stays.csv")
print(stays.head(6))
fig, ax = figure()
ax.hist(stays["time"], bins=20)
ax.set(xlabel="days in hospital", ylabel="patients")
save(fig, "stays.svg")

# Who left without the event?
fig, ax = figure()
first = stays.head(20)
for color, seen, value in (("#eb6834", "censored", 0), ("#2a78d6", "discharged", 1)):
    own = first[first["discharged"] == value]
    ax.hlines(own.index + 1, 0, own["time"], color=color)
    ax.scatter(own["time"], own.index + 1, color=color, s=18, label=seen)
ax.legend()
ax.set(xlabel="days followed", ylabel="patient")
save(fig, "followed.svg")
censored = stays[stays["discharged"] == 0]
at_end = (censored["time"] == stays["time"].max()).sum()

# Why not leave them out?
kept = stays[stays["discharged"] == 1]
known = medians(stays.assign(group="all"), event="discharged")["median"][0]
ways = pd.DataFrame({"way": ["only the discharged", "censored as if discharged", "Kaplan-Meier"], "median": [kept["time"].median(), stays["time"].median(), known], "mean": [kept["time"].mean(), stays["time"].mean(), np.nan]})
print(ways)

# Which columns does an analysis need?
summary = pd.DataFrame({"what": ["patients", "discharged", "censored", "censored at the end", "shortest time", "longest time", "median age"], "value": [len(stays), stays["discharged"].sum(), len(censored), at_end, stays["time"].min(), stays["time"].max(), stays["age"].median()]})
print(summary, stays["hospital_type"].value_counts())
summary.to_csv("summary.csv", index=False)
ways.to_csv("ways.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
