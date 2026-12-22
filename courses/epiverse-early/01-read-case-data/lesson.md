# Get outbreak data out of files and databases

**The question.** An outbreak has begun. The cases are in a table, a zip archive, and a database at the ministry. How do you get them all
into one analysis?

**Why it matters.** Every day the data changes. A program that reads it gives today's report in seconds. Copying by hand gives mistakes.

**The goal.** Follow the first episode of Epiverse-TRACE's outbreak course: read a file, read a file inside an archive, ask questions of a database, and
read from a health information system.

## What you will learn

- How to read a table, and make one date out of three columns.
- How to read a table that is still zipped.
- What a database does better than a file, and enough SQL to use one.
- How to ask a health information system such as DHIS2 for its data.

## Data

| File | What it holds |
|---|---|
| `ebola_cases_2.csv` | Confirmed Ebola cases on 120 days of 2014 |
| `Marburg.zip` | One table: 43 people of the 2023 Marburg outbreak in Equatorial Guinea |

## Step: Read a table from a file.

The table has a row for each day, and the date in three columns: year, month and day. Put them together as year-month-day, with two digits
for month and day: `2014-05-18`. Dates written this way sort correctly, and nobody has to guess which number is the month.

1,847 cases were confirmed between May 18 and September 17.

## Step: Plot the cases of each day.

Always look at the data before you calculate anything. The horizontal axis counts the days since the first date. The daily number rises until September. The largest, 84, is on September 16.
Some days have no row at all: 120 rows cover 123 days. Lesson 4 deals with such gaps.

## Step: Read a file inside an archive.

`unzip` takes the table out of the archive and tells you where it is. The rest is as before.

This table was made from reports, and "not known" is written in two ways: an empty cell and `NK`. Turn both into a missing value now. Otherwise `NK` looks
like the name of a district.

## Step: Put the tables in a database.

A file is read whole. A database answers questions, and sends only the answer. Many people can use it at the same time, and each table has to be right in only one place.

The course connects to a public MySQL server. We build our own small database instead, so the lesson works without one. It has two tables:

- `people`: who they are.
- `reports`: what happened to them.

Both have a column `id`. It says which report belongs to which person.

## Step: Ask the database a question.

SQL reads almost like English: *select* these columns *from* this table *where* something is true, *order by* a column, and *limit* the answer to five rows.

## Step: Join two tables in the database.

A *left join* keeps every person, and adds the report with the same `id`. 12 people from Bata died.

The question mark in the query stands for a value given separately, here `"Bata"`. Always do it like this. If you paste a value into the text of the query, a name with a quote in it breaks
the query, or worse, changes what it does.

## Step: Take only the answer.

Let the database count. It goes through the rows and sends back six lines. With 43 people it makes no difference. With millions it does.

Look at Nsoc Nsomo: 11 probable cases, none confirmed, and all 11 dead. *Probable* means that no laboratory test showed it. If you count only confirmed cases, this district disappears.

## Read from a health information system

Many countries keep their case data in a system such as DHIS2 or SORMAS. Programs talk to it over the web: they ask for an address and get data back. This reads
from DHIS2's public demonstration server, whose user name and password are printed on its own website. The lesson's program leaves it out, because a demonstration server changes every day.

```bl
let key = {Authorization: "Basic " + base64_encode("admin:district")}
let server = "https://play.im.dhis2.org/stable-2-42-7-1/api"
let ask = |what| json_parse(http_get(f"{server}/{what}", key).body)

# What does this server collect?
let programs = ask("programs.json?fields=id,displayName&paging=false").programs
programs |> each(|p| println(f"{p.id}: {p.displayName}"))

# Three children of one programme, in one clinic:
let clinic = ask("organisationUnits.json?fields=id,displayName&filter=displayName:eq:Bucksal%20Clinic&paging=false").organisationUnits[0]
println(ask(f"tracker/enrollments.json?program=IpHINAT79UW&orgUnit={clinic.id}&fields=enrollment,enrolledAt,status&pageSize=3").enrollments)
```

In December 2026 it listed 14 programs. If the address no longer answers, find the current one on [play.im.dhis2.org](https://play.im.dhis2.org/). In R, the course's `readepi` does the same for DHIS2 and SORMAS.

Never write a real password in a program. Keep it in an environment variable, and read it with `env("DHIS2_PASSWORD")`.

## Common mistakes

- **Reading `NK` as a value.** Look for every way your source says "not known".
- **An age that is a word.** Ages here are groups, such as `30-34`. You can count them, but not take their mean.
- **Taking the whole table to count it.** Ask the database for the count.
- **A copy of patient data on your laptop.** Take only the columns you need, and leave out names.

## Your own data

`read_csv` reads commas, `read_tsv` tabs, and `read_excel` workbooks. For a database file, give its name: `sqlite("cases.db")`.

## Exercises

1. On which day were most cases confirmed, and how many?
2. How many women and men are in the Marburg table? Ask a database.
3. How many people have each status?
