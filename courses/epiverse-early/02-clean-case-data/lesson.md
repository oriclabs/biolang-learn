# Clean a messy table of cases, and question the dates

**The question.** A table of 15,003 Ebola cases writes an age as `25` and as `twenty-five`, women as `2`, `F` and `female`, and dates in four ways. Can
you still find out how long patients waited for a test?

**Why it matters.** Real case data comes from many clinics and many hands. Most of the work of an analysis is here, and a mistake made here spreads to every result.

**The goal.** Follow the second episode of Epiverse-TRACE's outbreak course: clean the table step by step, then do it all in one go. At the end, check a guess that
nobody sees: which number is the month.

## What you will learn

- How to look at a table before you change it.
- How to clean names, repeated rows, missing values, dates, codes and numbers.
- How dates that are in the wrong order show errors.
- Why `03/04/2015` is dangerous, and how the data itself can tell you what it means.

## Data

| File | What it holds |
|---|---|
| `simulated_ebola_2.csv` | 15,003 made-up Ebola cases with the faults of real data |

## Step: Look before you clean.

For each column, count what is missing and what the rest looks like: a number, a date, or text. One age in ten is a word. One gender in twenty is a number.
Nothing has been changed yet.

`cleanepi`, the course's R package, has `scan_data()` for this. It divides the missing values by the *known* ones, so it says 18.7% for gender. We divide by all rows: 15.8%.

## Step: Standardize the column names.

`date onset` becomes `date_onset`: small letters, no spaces. The first column has no name in the file. We call it `row`.

## Step: Remove what says nothing.

- **Constants.** `lab` is empty and `region` is the same for all. They can't tell two cases apart.
- **Repeated rows.** Three rows are exact copies. Each one would count a person twice.

Removing a column can make a row empty, and removing the row can make another column constant. So the program goes on until nothing changes. The small
example with five columns shows it: two columns and two rows are left.

Keep a note of what you remove. Someone will ask.

## Step: Write every missing value one way.

`NA`, `nan`, `null`, `N/A`, `missing`: all mean the same. In the small example half of all values are missing, and at first sight none is.

But be careful. `other` is an answer, not a missing value. So is `unknown`, sometimes: ask the people who collected the data.

## Step: Write every date one way.

The two date columns use four forms: `2014-05-18`, `03/15/2015`, `Sep /11/13` and `18/05/14`. Turn all into year-month-day.

1,259 dates of onset can't be read at all, such as `Dec /29/Y`: the year is lost. They become missing. Don't guess a year.

When both numbers could be a day, `cleanepi` takes the first one as the day. We do the same for now, and come back to it.

## Step: Check the order of events.

A patient falls ill first and gives a sample later. Of the first 100 cases, 63 have both dates, and in 24 of them the sample comes first. That can't be right. Of all cases, 676 are in the wrong order.

You can't see which of the two dates is wrong. Send the list back to those who have the records. For the analysis, leave these cases out and say how many there were.

## Step: Measure the time between two dates.

The *reporting delay* is the time from falling ill to the sample. We keep each case number once, and delays from 0 to 49 days.

Half of the 11,972 people waited 5 days or less. A long delay matters twice: the patient infects others in the meantime, and the latest days of a report always look too good.

## Step: Translate codes with a dictionary.

A dictionary says what each code means: `1`, `M` and `m` are *male*. Gender was written in 9 ways, counting the missing one. Now there are two, and 2,368 not known.

A dictionary is a small table. Keep it with your data, so that everybody can check it.

## Step: Turn words into numbers.

`twenty-five` becomes 25. Now you can take the mean age: 34.8 years.

## Step: Clean in one go.

Each step was a function, so the whole cleaning is one chain. Tomorrow's table goes through the same chain.

One thing remains: 1,143 rows have a case number that was already used, although nothing else in them is the same. The course doesn't mention it. In real data you would have to find out whether these are new people or the same person ill again.

## Step: Question the guess.

`03/04/2015` is March 4 in the United States, and April 3 nearly everywhere else. Which is it here? Look at the dates that leave no choice:

- With month first only, such as `03/15/2015`: 1,136 onsets and 1,265 samples.
- With day first only, such as `15/03/2015`: none.

If the day came first, more than half of these dates would start with a number above 12. None does. So this column has the **month first**, and the usual guess was wrong for 642 onsets and 755 samples. Even the
first case is affected: its sample was taken on June 4, not on April 6.

Every one of the wrong dates looks fine. No program complained, and the number of cases in the wrong order hardly changes, from 676 to 678.
We kept the guess above so that you can compare with the course. In your own work, look first, then choose.

## Step: Practise on ten patients.

`cleanepi` has a small table of patients. Two of ten were admitted long *before* their positive test: 74 and 210 days. One date of birth is `-99`, a common code for "not known".

Here, too, the births have the month first, as in `02/20/1952`. The admission dates in the same table have the day first, as in `28/01/2021`. We read each
column its own way, so some ages differ from those in the course.

## Common mistakes

- **Cleaning by hand in a spreadsheet.** Nobody can repeat it, and nobody can check it. Spreadsheets also change dates on their own.
- **Overwriting the original.** Always keep the file as it came.
- **Deleting what looks odd.** Mark it, count it, ask.
- **Trusting a clean-looking date.** Look for the dates that leave no choice.

## Your own data

Start with the first and the last step: what is in each column, and in which order are the dates written? Then change the dictionary and the list of words for "missing".

## Exercises

1. In how many ways is `status` written? Which ones?
2. Turn `yes`, `Y`, `no`, `N`, `y` into 1 and 0.
3. `04/05/2021` can be two days. How far apart are they?
