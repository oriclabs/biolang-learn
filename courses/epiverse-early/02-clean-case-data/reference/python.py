"""The lesson in pandas and matplotlib, written by us. Run from the lesson's folder, with data/
beside it."""
import re

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"


def bars(values, xlabel, file):
    fig, ax = plt.subplots(figsize=(5.6, 3.2), layout="constrained")
    ax.hist(values, bins=np.arange(values.min() - 0.5, values.max() + 1.5))
    ax.set(xlabel=xlabel, ylabel="count")
    fig.savefig(file)
    plt.close(fig)


# Look before you clean.
raw = pd.read_csv("data/simulated_ebola_2.csv", dtype=str).rename(columns={"Unnamed: 0": ""})
print(f"{len(raw)} rows, {raw.shape[1]} columns: {', '.join(raw.columns)}")
NUMBER, DATED = r"^-?[0-9]+(?:[.][0-9]+)?$", r"[0-9] ?/|^[0-9]{4}-"
def scan(name):
    known = raw[name].dropna()
    number, date = known.str.contains(NUMBER), known.str.contains(DATED)
    return {"column": name, "missing": 100 * raw[name].isna().mean(), "number": 100 * number.mean(), "date": 100 * date.mean(), "text": 100 * (~number & ~date).mean()}
scanned = pd.DataFrame([scan(c) for c in ["age", "gender", "status", "date onset", "date sample", "region"]])
for r in scanned.itertuples():
    print(f"{r.column}: missing {r.missing:.1f}%, numbers {r.number:.1f}%, dates {r.date:.1f}%, text {r.text:.1f}%")

# Standardize the column names.
# The first column has no name in the file. The rest get small letters and no spaces.
def tidy_name(name):
    return re.sub("[^a-z0-9]+", "_", name.strip().lower()) if name else "row"
named = raw.rename(columns=tidy_name)
print(f"names: {', '.join(named.columns)}")

# Remove what says nothing.
# A column with one value, or none, tells no two cases apart. A row that is empty can go too.
# Each removal can make a new constant, so go on until nothing changes.
def remove_constants(t):
    kept = t.dropna(how="all")
    kept = kept.loc[:, kept.nunique(dropna=False) > 1]
    return kept if kept.shape == t.shape else remove_constants(kept)
varied = remove_constants(named)
print(f"columns left: {', '.join(varied.columns)}")
small = remove_constants(pd.DataFrame({"a": [1, 2, None, None], "b": [1, 3, None, None], "c": ["x", "x", "x", None], "d": ["y", "y", None, None], "e": None}))
print(f"small example: columns {', '.join(small.columns)}, {len(small)} rows")

# A repeated row counts one person twice.
cases = varied.drop_duplicates().reset_index(drop=True)
print(f"{len(varied) - len(cases)} repeated rows removed, {len(cases)} left")

# Write every missing value one way.
MISSING = ["", "na", "n/a", "nan", "null", "missing", "not available"]
def no_answer(t):
    return t.mask(t.apply(lambda c: c.astype(str).str.lower().isin(MISSING)))
messy = pd.DataFrame({"case_id": ["d1fafd", "53371b", "missing", "NAN"], "outcome": ["NA", "nan", "Recover", "null"], "hospital": ["Military Hospital", "Connaught Hospital", "other", "N/A"]})
answered = no_answer(messy)
print(f"small example: {answered.isna().sum().sum()} of 12 values are missing")
holes = no_answer(cases)[["age", "gender", "status", "date_onset", "date_sample"]].isna().sum().rename_axis("column").reset_index(name="missing")
print("missing:", ", ".join(f"{h.column} {h.missing}" for h in holes.itertuples()))

# Write every date one way.
def read_dates(column, month_first=False):
    """2014-05-18, 31/12/14, 03/15/2015 or Sep/11/13. When both numbers could be a day, the day
    comes first unless month_first says otherwise."""
    text = column.str.replace(" ", "")
    orders = ["%m/%d/%Y", "%d/%m/%Y"] if month_first else ["%d/%m/%Y", "%m/%d/%Y"]
    out = pd.to_datetime(text, format="%Y-%m-%d", errors="coerce")
    for order in [*orders, "%d/%m/%y", "%b/%d/%y"]:
        out = out.fillna(pd.to_datetime(text, format=order, errors="coerce"))
    return out
def dated(t):
    return t.assign(date_onset=read_dates(t["date_onset"]), date_sample=read_dates(t["date_sample"]))
with_dates = dated(cases)
for r in with_dates.head(4).itertuples():
    print(f"case {r.case_id}: onset {r.date_onset:%Y-%m-%d}, sample {r.date_sample:%Y-%m-%d}")
lost = cases["date_onset"][cases["date_onset"].notna() & with_dates["date_onset"].isna()]
print(f"no date can be read from {len(lost)} onsets, such as {' and '.join(lost[:2])}")

# Check the order of events.
def both_dates(t):
    return t.dropna(subset=["date_onset", "date_sample"])
def backwards(t):
    return (t["date_sample"] < t["date_onset"]).sum()
hundred = both_dates(with_dates.head(100))
print(f"first 100 cases: {len(hundred)} with both dates, {backwards(hundred)} sampled before they fell ill, {len(hundred) - backwards(hundred)} in order")
print(f"all cases: {len(both_dates(with_dates))} with both dates, {backwards(with_dates)} in the wrong order")

# Measure the time between two dates.
def with_delays(t):
    return t.assign(reporting_delay=(t["date_sample"] - t["date_onset"]).dt.days.astype("Int64"))
delayed = with_delays(with_dates)
days = delayed.drop_duplicates("case_id")["reporting_delay"].dropna()
days = days[(days >= 0) & (days < 50)].astype(int)
print(f"{len(days)} people with a delay from 0 to 49 days: median {days.median():.0f}, mean {days.mean():.2f}")
bars(days, "reporting_delay", "delays.svg")

# Translate codes with a dictionary.
GENDERS = {"1": "male", "2": "female", "M": "male", "F": "female", "m": "male", "f": "female", "male": "male", "female": "female"}
def decoded(t):
    return t.assign(gender=t["gender"].map(GENDERS))
coded = decoded(delayed)
count = coded["gender"].value_counts()
print(f"written {delayed['gender'].nunique(dropna=False)} ways before: female {count['female']}, male {count['male']}, not known {coded['gender'].isna().sum()}")

# Turn words into numbers.
UNITS = "zero one two three four five six seven eight nine ten eleven twelve thirteen fourteen fifteen sixteen seventeen eighteen nineteen".split()
WORDS = {w: i for i, w in enumerate(UNITS)} | {w: 10 * i for i, w in enumerate("twenty thirty forty fifty sixty seventy eighty ninety".split(), 2)} | {"one hundred": 100}
def to_number(v):
    if pd.isna(v):
        return np.nan
    return float(v) if re.match(NUMBER, v) else float(sum(WORDS[w] for w in v.split("-")))
def aged(t):
    return t.assign(age=t["age"].map(to_number))
ages = aged(coded)["age"].dropna()
print(f"twenty-five is {to_number('twenty-five')}; ages known {len(ages)}, mean {ages.mean():.2f}, highest {ages.max()}")

# Clean in one go.
cleaned = raw.rename(columns=tidy_name).pipe(remove_constants).drop_duplicates().pipe(dated).pipe(with_delays).pipe(decoded).pipe(aged)
print(f"{len(cleaned)} rows, {cleaned.shape[1]} columns")
ids = cleaned["case_id"].astype(int)
print(f"case numbers from {ids.min()} to {ids.max()}, {ids.duplicated().sum()} used again")

# Question the guess.
# Dates such as 03/15/2015 must have the month first. Is there any that must have the day first?
def evidence(name):
    pairs = cases[name].str.extract(r"^([0-9]{2})/([0-9]{2})/[0-9]{4}$").dropna().astype(int)
    first, second = pairs[0], pairs[1]
    return {"column": name, "slashes": len(pairs), "month_first": (second > 12).sum(), "day_first": (first > 12).sum(), "either": ((first <= 12) & (second <= 12) & (first != second)).sum()}
proof = pd.DataFrame([evidence("date_onset"), evidence("date_sample")])
for e in proof.itertuples():
    print(f"{e.column}: {e.slashes} with slashes, {e.month_first} surely month first, {e.day_first} surely day first, {e.either} could be either")
again = pd.DataFrame({c: read_dates(cases[c], month_first=True) for c in ["date_onset", "date_sample"]})
changed = {c: (again[c].notna() & (again[c] != with_dates[c])).sum() for c in again}
print(f"read with the month first, {changed['date_onset']} onsets and {changed['date_sample']} samples change; {backwards(again)} are in the wrong order")

# Practise on ten patients.
patients = pd.DataFrame([["PS001P2", "Dec 01, 2020", "01/12/2020", "06/01/1972"], ["PS002P2", "Jan 01, 2021", "28/01/2021", "02/20/1952"], ["PS004P2-1", "Feb 11, 2021", "15/02/2021", "06/15/1961"], ["PS003P2", "Feb 01, 2021", "11/02/2021", "11/11/1947"], ["P0005P2", "Feb 16, 2021", "17/02/2021", "09/26/2000"],
    ["PS006P2", "May 02, 2021", "17/02/2021", "-99"], ["PB500P2", "Feb 19, 2021", "28/02/2021", "11/03/1989"], ["PS008P2", "Sep 20, 2021", "22/02/2021", "10/05/1976"], ["PS010P2", "Feb 26, 2021", "02/03/2021", "09/23/1991"], ["PS011P2", "Mar 03, 2021", "05/03/2021", "02/08/1991"]],
    columns=["study_id", "tested", "came", "born"])
def age_on(born, day):
    """Whole years lived, and the whole months since the last birthday."""
    if pd.isna(born):
        return pd.NA, pd.NA
    return divmod(12 * (day.year - born.year) + day.month - born.month - (day.day < born.day), 12)
admitted = pd.DataFrame({"study_id": patients["study_id"], "positive_test": pd.to_datetime(patients["tested"], format="%b %d, %Y"), "admission": pd.to_datetime(patients["came"], format="%d/%m/%Y")})
admitted["days_to_admission"] = (admitted["admission"] - admitted["positive_test"]).dt.days
admitted["date_of_birth"] = pd.to_datetime(patients["born"], format="%m/%d/%Y", errors="coerce")
admitted[["age_in_years", "remainder_months"]] = [age_on(b, pd.Timestamp("2025-01-03")) for b in admitted["date_of_birth"]]
for r in admitted.itertuples():
    print(f"{r.study_id}: admitted {r.days_to_admission} days after the test, born {r.date_of_birth:%Y-%m-%d}, {r.age_in_years} years and {r.remainder_months} months" if pd.notna(r.date_of_birth) else f"{r.study_id}: admitted {r.days_to_admission} days after the test, born NA, NA years and NA months")
bars(admitted["days_to_admission"][admitted["days_to_admission"] >= 0], "days_to_admission", "admissions.svg")

for table, file in [(scanned, "scan.csv"), (holes, "missing.csv"), (cleaned, "cleaned.csv"), (proof, "formats.csv"), (admitted, "patients.csv")]:
    table.to_csv(file, index=False)
