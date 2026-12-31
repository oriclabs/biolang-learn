"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder, with data/ beside it."""
import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.duration.survfunc import survdiff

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


def test_row(what, rows, group):
    chi2, p = survdiff(rows["time"], rows["event"], rows[group])
    return {"test": what, "chi2": chi2, "df": rows[group].nunique() - 1, "p": p}


def group_rows(what, rows, group):
    """How many events each group has, and how many it would have if the groups did not differ."""
    names, expected = sorted(rows[group].unique()), {}
    for t in np.unique(rows.loc[rows["event"] == 1, "time"]):
        at_risk = rows[rows["time"] >= t]
        share = at_risk[group].value_counts() / len(at_risk)
        for g in share.index:
            expected[g] = expected.get(g, 0) + share[g] * ((rows["time"] == t) & (rows["event"] == 1)).sum()
    return [{"group": f"{what}: {g}", "n": (rows[group] == g).sum(), "observed": rows.loc[rows[group] == g, "event"].sum(), "expected": expected[g]} for g in names]


REMAINING = "probability of remaining in hospital"

# Does surgery make a difference?
stays = pd.read_csv("data/hospital_stays.csv").assign(event=lambda d: d["discharged"])
stays["operated"] = stays["surgery"].map({0: "no surgery", 1: "surgery"})
stays["who"] = stays["sex"].map({0: "women", 1: "men"})
surgery = test_row("surgery", stays, "operated")
print(surgery)
curves(stays.assign(group=stays["operated"]), "surgery.svg", REMAINING, note=f"log-rank p = {surgery['p']:.2g}")

# Where does that number come from?
print(pd.DataFrame(group_rows("surgery", stays, "operated")))

# Does sex make a difference?
sex = test_row("sex", stays, "who")
print(sex)
curves(stays.assign(group=stays["who"]), "sex.svg", REMAINING, note=f"log-rank p = {sex['p']:.2g}")

# Which fruit goes off first?
bowl = pd.read_csv("data/fruit_bowl.csv").assign(event=lambda d: d["gone_off"], group=lambda d: d["fruit"])
fruit = test_row("fruit", bowl, "fruit")
curves(bowl, "fruit.svg", "still good", note=f"log-rank p = {fruit['p']:.2g}")
print(medians(bowl), fruit)

# May you trust the test?
print(1 - stays.groupby("operated")["event"].mean(), 1 - bowl.groupby("fruit")["event"].mean())
pd.DataFrame([surgery, sex, fruit]).to_csv("tests.csv", index=False)
pd.DataFrame(group_rows("surgery", stays, "operated") + group_rows("sex", stays, "who") + group_rows("fruit", bowl, "fruit")).to_csv("groups.csv", index=False)
medians(bowl).to_csv("medians.csv", index=False)

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
