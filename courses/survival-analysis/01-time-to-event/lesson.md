# How long until it happens? Time-to-event data

**The question.** How long do patients stay in hospital?

**Why it matters.** Many answers in biology and medicine are times that end with an **event**: a relapse, a failure, a
seed that germinates. Often the event is not seen, because the study ends first. The usual methods have no place for
that. The methods that do are called survival analysis, after their first questions, which were about death.

**The goal.** Know what a censored time says, and why it must not be thrown away.

## What you will learn

- What time-to-event data looks like.
- What right-censoring and interval-censoring are.
- What goes wrong when the censored are left out.

## Data

The stays of 210 patients in hospital. The lessons follow the course
[Survival analysis](https://cambiotraining.github.io/stats-survival-analysis/) of the University of Cambridge, chapter
by chapter, and compare every number it prints with ours.

## Step: What does such data look like?

Each row is one patient, with the days followed (`time`) and whether the patient was discharged then
(`discharged`, 1 or 0). The remaining columns may explain the time: age, sex, surgery, admission at a weekend, and
the type of the hospital.

Most stays are short and a few are very long. A straight line with normal errors would not describe that, and it
could even foretell a stay of less than no days.

## Step: Who left without the event?

Look at patient 5: 60.5 days, and `discharged` is 0. This patient was still in hospital when the study ended. We do
not know how long the stay was. We do know that it was longer than 60.5 days.

That is **right-censoring**, and 21 of the 210 patients are censored. Only 6 of them reached the end of the study.
The other 15 left earlier, for example because they moved to another hospital.

There is also **interval-censoring**: a seedling that was not there yesterday and is there today came up some time
in between. The methods of this course are for right-censoring.

## Step: Why not leave them out?

It is tempting to keep only the patients whose time is known. But the longer a stay is, the more likely it is that
something cuts it short, so mostly long stays would be thrown away. The table shows what that does: the median of
those who were discharged is 7 days. Counting the censored as if they had been discharged gives 7.5 days.

Both are too short. The next lesson has a method that uses what we do know about each patient, and it says 8 days.
The difference is small here because only one patient in ten is censored. With more censoring it grows.

The last line of this step shows how much the method can use. It pretends that the study ended after 5 days: more
than half of the patients are then censored, and still the share who stay longer than 5 days is estimated well.

## Step: Which columns does an analysis need?

Two are enough: how long each one was followed, and whether the event was seen at the end of that time. Further
columns hold what may explain the times.

Each row must be one individual, and the rows must not depend on each other. What an individual is follows from the
event: a patient for a discharge, a machine for a failure, a tooth for its eruption.

The course's text speaks of 200 patients followed for up to 30 days. Its data, which we use, has 210 patients and
goes on to day 60.5.

## Step: Are these the numbers of the course?

The table compares the numbers that the course prints with ours.

## Exercises

1. Which share of the patients is censored in each type of hospital?
2. How many patients are known to have stayed longer than 30 days?
3. For how many patients do we not know whether they stayed longer than 30 days?

## Common mistakes

- **Leaving out the censored.** What remains are mostly short times.
- **Taking a censored time for the time of the event.** It is only the least it can be.
- **Counting one individual twice.** The rows must not depend on each other.
