"""The lesson in pandas, statsmodels and matplotlib, written by us. Run from the lesson's folder."""
import math
from datetime import date, timedelta
from statistics import NormalDist

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"

# Simulate an outbreak.
# The same simple random numbers in every language: each is the last times 48271, modulo 2^31 - 1.
MODULUS = 2147483647
FIRST_DAY = date(2023, 1, 1)
def day(t):
    return FIRST_DAY + timedelta(days=math.floor(t))
def log_normal(u, middle, spread):
    return math.exp(middle + spread * NormalDist().inv_cdf(u))
def contacts(u):
    k, p = 0, math.exp(-2)
    total = p
    while u > total:
        k += 1
        p *= 2 / k
        total += p
    return k
# Each case meets 2 people on average while infectious, and infects each with a chance of a half.
def simulate(seed, male_share, most=1500):
    state, infected, people = seed, [0.0], []
    for start in infected:  # the list grows while we walk along it
        u = []
        for _ in range(40):
            state = state * 48271 % MODULUS
            u.append(state / MODULUS)
        admitted = u[3] < 0.2
        died = u[4] < (0.5 if admitted else 0.05)
        people.append({"id": len(people) + 1, "sex": "m" if u[0] < male_share else "f", "age": 1 + math.floor(90 * u[1]),
            "case_type": "confirmed" if u[2] < 0.5 else "probable" if u[2] < 0.8 else "suspected", "date_onset": day(start),
            "date_admission": day(start + log_normal(u[5], 1.5, 0.5)) if admitted else None, "outcome": "died" if died else "recovered", "date_outcome": day(start + log_normal(u[6], 2.5, 0.5)) if died else None})
        infectious = log_normal(u[7], 2, 0.5)
        if len(infected) < most:
            infected.extend([start + infectious * u[10 + 2 * j] for j in range(contacts(u[8])) if u[9 + 2 * j] < 0.5])
    return pd.DataFrame(people).astype({"date_onset": "datetime64[ns]", "date_admission": "datetime64[ns]", "date_outcome": "datetime64[ns]"})
cases = simulate(49, 0.5)
first, last_day = cases["date_onset"].min(), cases["date_onset"].max()
print(f"{len(cases)} cases from {first:%Y-%m-%d} to {last_day:%Y-%m-%d}, {(cases['outcome'] == 'died').sum()} deaths")
for r in cases.head(3).itertuples():
    print(f"case {r.id}: {r.sex}, {r.age}, {r.case_type}, ill on {r.date_onset:%Y-%m-%d}, {r.outcome}")

# Count the cases of each day.
daily = cases["date_onset"].value_counts().reindex(pd.date_range(first, last_day), fill_value=0).rename_axis("start").reset_index(name="count")
top = daily.loc[daily["count"].idxmax()]
print(f"{len(daily)} days, {(daily['count'] == 0).sum()} without a case; most on {top['start']:%Y-%m-%d}: {top['count']}")

# Count by week.
def monday(days):
    return days - pd.to_timedelta(days.dt.dayofweek, unit="D")
def weeks_of(data):
    return pd.date_range(*monday(data["date_onset"].agg(["min", "max"])), freq="7D")
def week_label(start):
    return start.dt.strftime("%G-W%V")
weekly = monday(cases["date_onset"]).value_counts().reindex(weeks_of(cases), fill_value=0).rename_axis("start").reset_index(name="count")
weekly.insert(1, "label", week_label(weekly["start"]))
top = weekly.loc[weekly["count"].idxmax()]
print(f"{len(weekly)} weeks, {(weekly['count'] == 0).sum()} without a case; most in {top['label']}: {top['count']}")

# Count groups apart.
# A row for every week and group, zeros included: each group then has the same dates.
def by_week(data, groups):
    every = pd.MultiIndex.from_product([*[sorted(data[g].unique()) for g in groups], weeks_of(data)], names=[*groups, "start"])
    counts = data.assign(start=monday(data["date_onset"])).groupby([*groups, "start"]).size().reindex(every, fill_value=0).reset_index(name="count")
    return counts.assign(label=week_label(counts["start"]))
grouped = by_week(cases, ["sex", "case_type"])
print(f"{len(grouped)} rows for {len(grouped.drop_duplicates(['sex', 'case_type']))} groups, {(grouped['count'] > 0).sum()} of them with cases")
sexes, types = grouped.groupby("sex")["count"].sum(), grouped.groupby("case_type")["count"].sum()
print(f"women {sexes['f']}, men {sexes['m']}; {', '.join(f'{t} {n}' for t, n in types.items())}")

# Count two dates every two weeks.
# Periods of 14 days, counted from 1970-01-01 as incidence2 does.
events = cases.melt(id_vars=["sex", "case_type"], value_vars=["date_onset", "date_outcome"], var_name="what", value_name="start").dropna(subset="start")
events["start"] = events["start"].dt.floor("14D")
biweekly = events.groupby(["what", "start", "sex", "case_type"]).size().reset_index(name="count")
print(f"{len(biweekly)} rows with cases; outcomes from {biweekly.loc[biweekly['what'] == 'date_outcome', 'start'].min():%Y-%m-%d}")

# Draw the epidemic curve.
COLOURS = ["#0077BB", "#33BBEE", "#009988"]
def curve(panels, file, days=7, fills=None, colours=COLOURS, title=None, xlabel="Date", ylabel="count", rows=1, size=(5.6, 3.2), angle=0, form=None, extra=None, **style):
    """Bars from the first day of each period, one panel for each name, stacked by a column."""
    fig, axes = plt.subplots(rows, -(-len(panels) // rows), figsize=size, sharex=True, sharey=True, squeeze=False, layout="constrained")
    for ax, (name, data) in zip(axes.flat, panels.items()):
        table = data.pivot_table(index="start", columns=fills, values="count", aggfunc="sum", fill_value=0) if fills else data.groupby("start")[["count"]].sum()
        below = np.zeros(len(table))
        for column, colour in zip(table.columns, colours):
            ax.bar(table.index, table[column], width=days, align="edge", bottom=below, color=colour, label=column, **({"alpha": 0.7} | style))
            below = below + table[column].to_numpy()
        ax.set_title(name)
        ax.tick_params(axis="x", rotation=angle)
        if form:
            ax.xaxis.set_major_formatter(matplotlib.dates.DateFormatter(form))
        else:
            ax.xaxis.set_major_formatter(matplotlib.dates.ConciseDateFormatter(ax.xaxis.get_major_locator()))
        if extra:
            extra(ax, name)
    if fills:
        axes[0, -1].legend(title=fills)
    fig.suptitle(title or "")
    fig.supxlabel(xlabel)
    fig.supylabel(ylabel)
    fig.savefig(file)
    plt.close(fig)
curve({"": daily}, "daily.svg", days=1)
curve({"": weekly}, "weekly.svg")
curve({"": weekly}, "weekly_titled.svg", title="Epidemic curve, simulated outbreak", xlabel="Time (in weeks)", ylabel="Number of cases")

# Draw the groups.
def panels(data, column):
    return dict(list(data.groupby(column)))
curve(panels(grouped.assign(group=grouped["sex"] + ", " + grouped["case_type"]), "group"), "weekly_groups.svg", rows=2, size=(7.2, 4.2), xlabel="Time (in weeks)", ylabel="weekly cases")
curve(panels(grouped, "sex"), "weekly_types.svg", fills="case_type", size=(7.2, 3.2))
curve(panels(grouped, "case_type"), "weekly_sexes.svg", fills="sex", size=(7.2, 3.2), angle=45)
curve(panels(biweekly, "what"), "biweekly.svg", days=14, fills="case_type", rows=2, size=(5.6, 4.2))

# Describe a curve.
# Another outbreak, in which one case in five is a man.
import statsmodels.api as sm
other = simulate(19, 0.2)
by_sex = by_week(other, ["sex"])
by_sex["week"] = by_sex.groupby("sex").cumcount()
early = by_sex[by_sex["week"] < 15]
fits = {s: sm.GLM(d["count"], sm.add_constant(d["week"]), family=sm.families.Poisson()).fit(tol=1e-12) for s, d in early.groupby("sex")}
summary = pd.DataFrame([{"sex": s, "cases": d["count"].sum(), "peak": d["count"].max(), "peak_week": d.loc[d["count"].idxmax(), "label"], "growth": fits[s].params["week"], "doubling_weeks": math.log(2) / fits[s].params["week"]} for s, d in by_sex.groupby("sex")])
for r in summary.itertuples():
    print(f"{r.sex}: {r.cases} cases, peak {r.peak} in {r.peak_week}, doubling every {r.doubling_weeks:.1f} weeks at first")

# Fit the growth, with a band for its uncertainty.
def fitted(s):
    p = fits[s].get_prediction().summary_frame()
    return pd.DataFrame({"sex": s, "start": early.loc[early["sex"] == s, "start"], "count": p["mean"], "low": p["mean_ci_lower"], "high": p["mean_ci_upper"]})
growth = pd.concat([fitted(s) for s in fits], ignore_index=True)
for _, r in growth[growth["start"] == growth["start"].max()].iterrows():
    print(f"{r['sex']}: {r['count']:.1f} cases expected in week 15, between {r.low:.1f} and {r.high:.1f}")
def band(ax, s):
    g = growth[growth["sex"] == s]
    middle = g["start"] + pd.Timedelta(days=3.5)
    ax.fill_between(middle, g["low"], g["high"], color="#f1de07", alpha=0.5)
    ax.plot(middle, g["count"], color="black")
curve(panels(by_sex, "sex"), "growth.svg", size=(7.2, 3.2), angle=45, alpha=0.3, extra=band, xlabel="Time (in weeks)", ylabel="Number of new cases")

# Add up the cases.
cumulative = weekly.assign(count=weekly["count"].cumsum())
half = cumulative.loc[cumulative["count"] >= len(cases) / 2, "start"].iloc[0]
print(f"half of all cases by the week of {half:%Y-%m-%d}")
curve({"": cumulative}, "cumulative.svg", ylabel="cumulative count")

# Work back to the exposure.
# Measles: days from infection to illness, log-normal (Lessler and others, 2009).
days = np.arange(1, 251) / 10
density = np.exp(-((np.log(days) - 2.526) ** 2) / (2 * 0.207**2)) / (days * 0.207 * math.sqrt(2 * math.pi))
print(f"measles: half fall ill within {math.exp(2.526):.1f} days, 95 of 100 between {math.exp(2.526 - 1.96 * 0.207):.1f} and {math.exp(2.526 + 1.96 * 0.207):.1f}")
fig, ax = plt.subplots(figsize=(5.6, 3.2), layout="constrained")
ax.fill_between(days, density, color="#0077BB", alpha=0.3)
ax.plot(days, density, color="black")
ax.set(xlabel="Days since infection", ylabel="Density")
fig.savefig("incubation.svg")

# A meal shared on day 0 to 2, and an incubation period of 3 to 7 days.
meal = pd.DataFrame({"day": range(3, 10), "cases": [1, 3, 6, 5, 3, 2, 1]})
print(f"first case on day {meal['day'].min()}, last on day {meal['day'].max()}: exposed between day {meal['day'].min() - 3} and day {meal['day'].max() - 7}")
fig, ax = plt.subplots(figsize=(6.4, 3.8), layout="constrained")
ax.axvspan(0, 2, color="red", alpha=0.15)
ax.bar(meal["day"], meal["cases"], width=0.8, color="steelblue")
for x, start, end, y, text, colour in [(3, 0, 3, 6.8, "Shortest incubation", "darkgreen"), (9, 2, 9, 7.5, "Longest incubation", "purple")]:
    ax.axvline(x, linestyle="dashed", color=colour)
    ax.plot([start, end], [y, y], color=colour)
    ax.text((start + end) / 2, y + 0.1, text, color=colour, ha="center", va="bottom")
ax.text(1, 4.8, "Exposed here", color="red", ha="center")
ax.text(3.15, 6.3, "First case", color="darkgreen")
ax.text(8.85, 6.3, "Last case", color="purple", ha="right")
ax.set(title="Work back from the first and the last case", xlabel="Day", ylabel="Number of cases", xticks=range(11), ylim=(0, 8.2))
fig.savefig("exposure.svg")

# Make the plot your own.
curve({"": daily}, "daily_styled.svg", days=1, colours=["lightblue"], edgecolor="blue", alpha=1, title="Daily outbreak cases", ylabel="Number of new cases", angle=45, form="%d %b")
daily_sexes = cases.groupby(["sex", "date_onset"]).size().reset_index(name="count").rename(columns={"date_onset": "start"})
def recolour(ax, s):
    for bar in ax.patches:
        bar.set_color({"f": "lightblue", "m": "lightpink"}[s])
curve(panels(daily_sexes, "sex"), "daily_sexes.svg", days=1, alpha=1, title="Daily outbreak cases by sex", ylabel="Number of cases", size=(7.2, 3.2), angle=45, form="%d %b", extra=recolour)

grouped["row"] = grouped["sex"] + " " + grouped["case_type"] + " " + grouped["label"]
biweekly.insert(0, "row", biweekly["what"] + " " + biweekly["start"].dt.strftime("%Y-%m-%d") + " " + biweekly["sex"] + " " + biweekly["case_type"])
growth.insert(0, "row", growth["sex"] + " " + week_label(growth["start"]))
order = ["row", "start", "label", "sex", "case_type", "count"]
for table, file in [(cases, "linelist.csv"), (daily, "daily.csv"), (weekly, "weekly.csv"), (grouped[order], "groups.csv"), (biweekly, "biweekly.csv"), (summary, "summary.csv"), (growth, "growth.csv")]:
    table.to_csv(file, index=False)
