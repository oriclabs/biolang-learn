# Notice when the data changes under your analysis

**The question.** Your report runs every morning on fresh data. Last night somebody renamed a column. Will your program tell you, or
print a wrong number?

**Why it matters.** Those who collect the data and those who analyse it often work in different places. During an outbreak, columns are removed, renamed and rewritten without notice.

**The goal.** Follow the third episode of Epiverse-TRACE's outbreak course: say what each column is for, check it every time, and
stop when something is missing.

## What you will learn

- How to tag columns: this one is the date of onset, that one is the age.
- How to check that each still holds the right kind of value.
- When a warning is enough, and when a program should stop.

## Data

| File | What it holds |
|---|---|
| `cleaned_data.csv` | The course's own cleaned table of 15,000 made-up cases |

## Step: Read the clean table.

The table comes from the course. It was cleaned as in lesson 2.

## Step: Say which column plays which part.

Every hospital names its columns in its own way. `date_sample` here may be `reported_on` elsewhere. So write down once which column plays which part, and let the
rest of the analysis ask for the part.

R has a package for this, `linelist`. BioLang and Python don't, and don't need one: the table and a short list of tags do the same.

## Step: Check that the parts are what they should be.

Each part has kinds of values that make sense. An age is a number. A date of onset is a date, or a number of days. All five parts pass.

## Step: See what a change of kind does.

Now break the table in four ways that happen in real life:

- Ages with a word: `25 years`.
- Dates with dots: `15.03.2015`.
- Gender in codes: 1 and 2.
- A column with a new name.

Each check finds its fault. In the first two, the table still looks right to a person.

## Step: Stop the analysis when a check fails.

`validate_parts` gives the list back if everything is right, and stops the program if not. So it can stand in the middle of a chain. Put it right after reading the data. An
error in the morning is better than a wrong report in the afternoon.

## Step: Notice when a part gets lost.

Later steps drop columns too, often by accident. `keep` tells you which parts lost their column. When you explore, a note is enough. In a report that runs on its
own, use the strict form and stop.

`linelist` has the same choice: `lost_tags_action("warning")` or `lost_tags_action("error")`.

## Step: Keep the parts under their own names.

At the end, take only the tagged columns, under the names of their parts. Now every analysis after this one works with data from every hospital.

## When is it worth it?

For a table you analyse once, a careful look is enough. Tags and checks are for data that keeps coming: new rows, new columns, new people typing.

## Common mistakes

- **Checking only that the column exists.** The name can stay the same while the values change.
- **Ignoring warnings.** If nobody reads them, make them errors.
- **Checking the kind but not the values.** An age of 250 is a number. Check the limits, too, as in the exercises.

## Your own data

Change the tags to your columns. If you need another part, such as `vaccinated`, add it to `parts` with the kinds it may have.

## Exercises

1. Is every age between 0 and 120?
2. Is every case number used only once?
3. Which of `case_id`, `date_onset`, `outcome` and `hospital` are missing from today's table?
