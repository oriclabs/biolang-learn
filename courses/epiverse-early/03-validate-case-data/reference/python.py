"""The lesson in pandas, written by us: pandas has no line list, so the parts are a dictionary and
the checks are ours. Run from the lesson's folder, with data/ beside it."""
import warnings

import pandas as pd

# Read the clean table.
cases = pd.read_csv("data/cleaned_data.csv", parse_dates=["date_onset", "date_sample"])
print(f"{len(cases)} cases, columns {', '.join(cases.columns)}")

# Say which column plays which part.
# The parts an outbreak analysis knows, and the kinds of values each may hold.
PARTS = {"id": ["number", "text"], "date_onset": ["date", "number"], "date_reporting": ["date", "number"], "date_admission": ["date", "number"], "date_outcome": ["date", "number"], "gender": ["text"], "age": ["number"], "location": ["text"], "outcome": ["text"]}
def tag(data, **tags):
    assert tags.keys() <= PARTS.keys(), f"no such part: {tags.keys() - PARTS.keys()}"
    return {"data": data, "tags": tags}
linelist = tag(cases, age="age", date_onset="date_onset", date_reporting="date_sample", gender="gender", id="case_id")
for part, column in linelist["tags"].items():
    print(f"{part}: column {column}")

# Check that the parts are what they should be.
def kind(v):
    if pd.api.types.is_datetime64_any_dtype(v):
        return "date"
    return "number" if pd.api.types.is_numeric_dtype(v) else "text"
def check(name, linelist):
    rows = []
    for part, column in linelist["tags"].items():
        found = kind(linelist["data"][column]) if column in linelist["data"] else "missing"
        rows.append({"check": f"{name}: {part}", "when": name, "part": part, "column": column, "found": found, "ok": "yes" if found in PARTS[part] else "no"})
    return rows
def tell(c):
    print(f"{c['when']}: {c['part']}, {c['found']}" + ("" if c["ok"] == "yes" else f", should be {' or '.join(PARTS[c['part']])}"))
checks = check("today", linelist)
for c in checks:
    tell(c)

# See what a change of kind does.
age_words = cases.assign(age=cases["age"].map(lambda v: f"{v:g} years", na_action="ignore"))
dates_dotted = cases.assign(date_onset=cases["date_onset"].dt.strftime("%d.%m.%Y"))
gender_codes = cases.assign(gender=cases["gender"].map({"female": 1, "male": 2}))
changed = check("age in words", tag(age_words, age="age")) + check("dates with dots", tag(dates_dotted, date_onset="date_onset")) + check("gender in codes", tag(gender_codes, gender="gender")) + check("column renamed", tag(cases.rename(columns={"age": "years"}), age="age"))
for c in changed:
    tell(c)

# Stop the analysis when a check fails.
def validate_parts(linelist):
    wrong = [f"{c['part']}: {c['found']}" for c in check("now", linelist) if c["ok"] == "no"]
    if wrong:
        raise TypeError(", ".join(wrong))
    return linelist
def passes(linelist):
    try:
        return str(bool(validate_parts(linelist))).lower()
    except TypeError:
        return "false"
print(f"today's list passes: {passes(linelist)}; with ages in words: {passes(tag(age_words, age='age'))}")

# Notice when a part gets lost.
def keep(linelist, columns):
    lost = [part for part, column in linelist["tags"].items() if column not in columns]
    if lost:
        warnings.warn(f"these parts lost their column: {', '.join(lost)}")
    return {"data": linelist["data"][columns], "tags": {p: c for p, c in linelist["tags"].items() if c in columns}}
with warnings.catch_warnings(record=True) as notes:
    warnings.simplefilter("always")
    kept = keep(linelist, ["case_id", "gender"])
for note in notes:
    print(f"Note: {note.message}")
genders = kept["data"]["gender"].value_counts().rename_axis("gender").reset_index(name="cases")
for r in genders.itertuples():
    print(f"{r.gender}: {r.cases}")
# A warning can be turned into an error, as linelist's lost_tags_action("error") does.
with warnings.catch_warnings():
    warnings.simplefilter("error")
    try:
        keep(linelist, ["case_id", "gender"])
        strict = "goes on"
    except UserWarning:
        strict = "stops"
print(f"with strict on, the analysis {strict}")

# Keep the parts under their own names.
def parts_only(linelist):
    return pd.DataFrame({part: linelist["data"][column] for part, column in linelist["tags"].items()})
tagged = parts_only(validate_parts(linelist))
print(f"{len(tagged)} rows, {tagged.shape[1]} columns: {', '.join(sorted(tagged.columns))}")

pd.DataFrame(checks + changed).to_csv("checks.csv", index=False)
genders.to_csv("genders.csv", index=False)
tagged.assign(row=range(1, len(tagged) + 1))[["row", "id", "date_onset", "date_reporting", "gender", "age"]].to_csv("tagged.csv", index=False)
