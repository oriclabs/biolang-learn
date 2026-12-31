# Three curves or more

**The question.** Do public, private and teaching hospitals keep their patients equally long?

**Why it matters.** Often there are more than two groups. Testing every pair at once gives many chances for a false alarm.
The way out is the one of an analysis of variance: first one test for all the groups, then the pairs, with corrected
p-values.

**The goal.** Compare several curves without fooling yourself.

## What you will learn

- What the log-rank test says about three groups.
- How to compare the pairs afterwards.
- When not to.

## Data

The stays of 210 patients, 70 in each type of hospital, and the days until 52 pieces of fruit went off.

## Step: Does the type of hospital matter?

The curve of the private hospitals falls fastest. Half of their patients are home after 5.75 days, against 10.5 days in
public and 9.5 in teaching hospitals.

The null hypothesis is now that all three curves are the same. The chi-square of 7.9 on 2 degrees of freedom gives
p = 0.02. At least one group differs, but the test does not say which.

## Step: Which of the types differ?

Three groups make three pairs, and each gets a log-rank test of its own. Holm's method then raises the p-values, because
three tests give three chances for a false alarm.

Private hospitals differ from public ones (p = 0.046) and from teaching ones (p = 0.044). Public and teaching hospitals do
not differ (p = 0.82). Both small values are close to 0.05, so this is no strong evidence.

It also does not say why. Private hospitals may send people home sooner, or they may take people who are less ill.

## Step: And three kinds of fruit?

The customer of the last lesson repeated the experiment with apples. Now p = 0.056, just above the usual limit of 0.05.

The doubts are the same as before: fruit is bought in bunches, and ripe fruit is eaten first.

## Step: What if you had compared the pairs anyway?

You should not, because the test of all three found nothing. The table shows what would have come out: no pair is below
0.05 after the correction. Before the correction, apples and bananas have p = 0.03, which is the kind of false alarm that
the order of the steps guards against.

This time the correction is the one of Benjamini and Hochberg, as in the course.

## Step: Are these the numbers of the course?

25 numbers that the course prints, beside ours. All agree.

## Exercises

1. Make four groups of patients by sex and surgery. Do their curves differ?
2. Which pairs of these four groups differ after Holm's correction?

## Common mistakes

- **Starting with the pairs.** The more pairs there are, the more false alarms.
- **Reporting uncorrected p-values** of pairs.
- **Taking p = 0.056 for something else than p = 0.049.** The evidence is nearly the same.
