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


def curves(rows, file, ylabel="survival", xlabel="days", events=False, note=""):
    """The curves of the groups in the column "group", with ranges, medians and what is counted below them."""
    rows = rows if "group" in rows else rows.assign(group="all")
    names = sorted(rows["group"].unique())
    fig, axes = figure(5.6, 4.4, nrows=3 if events else 2, height_ratios=[5, 1, 1] if events else [5, 1])
    ax, k, middle = axes[0], steps_of(rows), medians(rows)
    for color, name in zip(COLORS, names):
        own = k[k["group"] == name]
        t, s, low, high = (np.concatenate([[0 if c == "time" else 1], own[c]]) for c in ("time", "survival", "lower", "upper"))
        ax.step(t, s, where="post", color=color, label=name)
        ax.fill_between(t, low, high, step="post", color=color, alpha=0.15, linewidth=0)
        left = own[own["censored"] > 0]
        ax.plot(left["time"], left["survival"], "+", color=color)
    for m in middle["median"].dropna():
        ax.plot([0, m, m], [0.5, 0.5, 0], "--", color="#666666", linewidth=1)
    ax.set(xlabel=xlabel, ylabel=ylabel, ylim=(0, 1.02), xlim=(0, None))
    ax.text(0.02, 0.04, note, transform=ax.transAxes)
    if len(names) > 1:
        ax.legend(loc="upper right")
    counts = [("still followed", lambda d, t: (d["time"] >= t).sum()), ("with the event so far", lambda d, t: ((d["time"] <= t) & (d["event"] == 1)).sum())]
    for below, (title, count) in zip(axes[1:], counts):
        below.set(xlim=ax.get_xlim(), ylim=(-0.5, len(names) - 0.5), yticks=range(len(names)), yticklabels=names, xticks=[])
        below.set_title(title, fontsize=9, loc="left")
        below.spines[:].set_visible(False)
        for i, name in enumerate(names):
            for t in ax.get_xticks():
                if t <= ax.get_xlim()[1]:
                    below.text(t, i, count(rows[rows["group"] == name], t), ha="center", va="center", fontsize=9)
    save(fig, file)


REMAINING = "probability of remaining in hospital"

# How is the curve computed?
stays = pd.read_csv("data/hospital_stays.csv").assign(event=lambda d: d["discharged"])
print(steps_of(stays.assign(group="all")).head(6))
curves(stays, "stay.svg", REMAINING)

# When has half of them gone?
whole = medians(stays.assign(group="all"))
print(whole)

# How many does each part of the curve rest on?
curves(stays, "stay_counts.svg", REMAINING, events=True)

# Do patients with surgery stay longer?
operated = stays["surgery"].map({0: "no surgery", 1: "surgery"})
by_surgery = stays.assign(group=operated)
curves(by_surgery, "surgery.svg", REMAINING, events=True)
surgery = medians(by_surgery)

# Do men and women differ?
sex = stays["sex"].map({0: "women", 1: "men"})
by_sex = stays.assign(group=sex)
curves(by_sex, "sex.svg", REMAINING)
sexes = medians(by_sex)

# What about both at once?
by_both = stays.assign(group=sex + ", " + operated)
curves(by_both, "both.svg", REMAINING)

# Which maker's parts last longer?
parts = pd.read_csv("data/parts.csv").assign(event=lambda d: d["failed"], group=lambda d: d["manufacturer"])
curves(parts, "parts.svg", "still working", "weeks")
fails = steps_of(parts).query("events > 0")
fails = fails.assign(step=fails["group"] + ", week " + fails["time"].astype(str))
every = pd.concat([whole, surgery, sexes, medians(by_both), medians(parts)])
print(every)
every.to_csv("medians.csv", index=False)
fails[["step", "at_risk", "events", "survival", "std_error", "lower", "upper"]].to_csv("parts.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
