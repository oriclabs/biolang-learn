# How many are still there? Kaplan-Meier curves

**The question.** What is the probability that a patient is still in hospital after so many days?

**Why it matters.** A **survival curve** shows that probability for every time. It starts at 1 and can only go down.
Nearly every paper with time-to-event data has one. Edward Kaplan and Paul Meier showed in 1958 how to estimate it when
some individuals are censored.

**The goal.** Draw such curves, one for all or one for each group, and read them.

## What you will learn

- How the curve is computed, step by step.
- How to read the median survival time and its interval.
- Why the number still followed belongs below the curve.

## Data

The stays of 210 patients in hospital, and the weeks until 68 machine parts of two makers failed.

## Step: How is the curve computed?

The idea is to go from one event to the next. On the first half day all 210 patients are there, and 5 are
discharged: a share of 205 / 210 = 0.976 stays. One more is censored, which leaves 204 at risk. Of these, 7 are
discharged on day 1, so 197 / 204 = 0.966 of them stay. The probability of staying beyond day 1 is the product,
0.943.

Censored patients count for as long as they are followed. Afterwards they leave the number at risk, and the curve
does not fall. That is how the method uses what is known about them, and nothing more.

`survival_curve` gives the whole table. `"Surv(time, discharged) ~ 1"` reads: the time and the event, for everybody
together. The small crosses on the curve are censored patients. The light band is the 95% confidence interval.

## Step: When has half of them gone?

The time at which the curve reaches one half is the **median survival time**: 8 days, with an interval from 6.5 to
10.5. Half of the patients can expect to be home by then.

The median is a better summary than the mean. A few very long stays pull the mean up, and with censored patients
the mean cannot even be computed.

The course's text gives 9.5 days here, but its own output says 8, as ours does.

## Step: How many does each part of the curve rest on?

After day 30, fewer than thirty patients are left, and each step is an opinion of few. Always show how many are
**still followed** below the curve. The second row of counts shows how many have had the event so far.

## Step: Do patients with surgery stay longer?

`~ group` draws one curve for each group. Patients without surgery go home sooner: their median is 6.5 days, against
12 days with surgery, and the bands hardly touch.

Whether that could be chance is a question for a test, which comes in the next lesson.

## Step: Do men and women differ?

Hardly. The medians are 7.5 days for men and 8 days for women, and the two bands lie on top of each other.

## Step: What about both at once?

Two groupings give four curves. In men and in women the patients with surgery stay longer. Each curve now rests on
some fifty patients, and the bands are wide.

## Step: Which maker's parts last longer?

These are the data of the course's exercise: the weeks until machine parts of two makers failed. Parts of maker A
last for a median of 25 weeks, those of maker B for 21.

The upper ends of both intervals are missing. The upper edge of the band never falls to one half, so nothing can be
said about how large the median may be. More than half of the parts were censored.

## Step: Are these the numbers of the course?

The table compares the numbers that the course prints with ours: the medians, and both curves of the parts.

## Exercises

`leaves.csv` holds the days until the leaves of a branch fell.

1. How many leaves are still on the branch on day 10?
2. How many have fallen by day 20?
3. By how many weeks do the medians of the two makers differ?
4. How many parts were taken out of the study by week 20 without a failure?

## Common mistakes

- **Showing a curve without its band.** The reader cannot see how sure it is.
- **Reading the far end of the curve.** It rests on very few individuals.
- **Giving a median that the curve never reaches.** If more than half are still there, there is no median yet.
