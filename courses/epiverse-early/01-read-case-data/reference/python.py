"""The lesson in pandas, matplotlib and Python's own sqlite3, written by us. Run from the lesson's
folder, with data/ beside it."""
import sqlite3

import matplotlib

matplotlib.use("svg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams["svg.hashsalt"] = "learn"
plt.rcParams["svg.fonttype"] = "none"

# Read a table from a file.
daily = pd.read_csv("data/ebola_cases_2.csv")
print(f"{len(daily)} days, columns {', '.join(daily.columns)}")
print(f"{daily['confirm'].sum()} confirmed cases")

# The date is spread over three columns: one date is easier to use.
days = pd.DataFrame({"date": pd.to_datetime(daily[["year", "month", "day"]]), "confirm": daily["confirm"]})
print(f"from {days['date'].min():%Y-%m-%d} to {days['date'].max():%Y-%m-%d}")

# Plot the cases of each day.
fig, ax = plt.subplots(figsize=(5.6, 3.2), layout="constrained")
ax.bar(days["date"], days["confirm"], width=0.9)
ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
ax.set(xlabel="Date", ylabel="Confirmed cases")
fig.savefig("daily_cases.svg")

# Read a file inside an archive.
marburg = pd.read_csv("data/Marburg.zip", keep_default_na=False)
print(f"{len(marburg)} people, {marburg.shape[1]} columns")

# Two spellings of "not known" become missing values.
def known(column):
    return column.where(~column.isin(["", "NA", "NK"]), None)
people = pd.DataFrame({"id": marburg["ID"], "gender": marburg["Gender"], "age": marburg["Age"], "district": known(marburg["Location_District"])})
reports = pd.DataFrame({"id": marburg["ID"], "status": marburg["Case_status"], "outcome": known(marburg["Outcome"]), "died": known(marburg["Date_death"])})
print(f"district not known for {people['district'].isna().sum()}, outcome for {reports['outcome'].isna().sum()}")

# Put the tables in a database.
db = sqlite3.connect(":memory:")
people.to_sql("people", db, index=False)
reports.to_sql("reports", db, index=False)
print(f"{len(people)} people and {len(reports)} reports stored")
print("tables:", ", ".join(pd.read_sql("SELECT name FROM sqlite_master WHERE type = 'table' ORDER BY name", db)["name"]))

# Ask the database a question.
women = pd.read_sql("SELECT id, gender, age, district FROM people WHERE gender = 'female' AND district IS NOT NULL ORDER BY id DESC LIMIT 5", db)
for r in women.itertuples():
    print(f"{r.id}: {r.gender}, {r.age}, {r.district}")

# Join two tables in the database.
bata = pd.read_sql("SELECT people.id, age, status, outcome, died FROM people LEFT JOIN reports ON people.id = reports.id WHERE district = ? AND outcome = 'death' ORDER BY died IS NULL, died, people.id", db, params=["Bata"])
print(f"{len(bata)} deaths in Bata, the first on {bata['died'][0]}")

# Take only the answer.
districts = pd.read_sql("SELECT coalesce(district, 'not known') AS district, count(*) AS people, sum(status = 'confirmed') AS confirmed, sum(status = 'probable') AS probable, sum(outcome = 'death') AS deaths FROM people LEFT JOIN reports ON people.id = reports.id WHERE status <> 'discarded' GROUP BY 1 ORDER BY 2 DESC, 1", db)
for r in districts.itertuples():
    print(f"{r.district}: {r.people} people, {r.confirmed} confirmed, {r.probable} probable, {r.deaths} deaths")
db.close()

days.to_csv("daily.csv", index=False)
women.to_csv("women.csv", index=False)
bata.to_csv("bata.csv", index=False)
districts.to_csv("districts.csv", index=False)
