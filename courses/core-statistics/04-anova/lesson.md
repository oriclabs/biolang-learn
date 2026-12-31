# Three groups at once: is any of them different?

**The question.** Oystercatchers feed on three kinds of shore: open to the waves, half sheltered and sheltered. Do
they feed at the same speed everywhere?

**Why it matters.** With three groups there are three pairs, with ten groups 45. Test each pair at 5% and you will
find differences that are not there. The analysis of variance (ANOVA) asks one question first: is there any
difference at all?

**The goal.** Fit the model, look at four pictures before you believe it, read the table, and only then ask which
groups differ.

## What you will learn

- What *F* compares, and how to read an ANOVA table.
- How to check a model by its residuals.
- What the four diagnostic pictures show.
- How Tukey's test compares all pairs without too many false alarms.

## Data

Feeding rates of 120 oystercatchers, 40 on each shore. A made-up set of three samples of 20. The weights of 18
young lobsters raised on three foods.

## Step: How fast do the birds feed on three kinds of shore?

On average 13.8 on the exposed shore, 17.1 on the partly sheltered one and 23.4 on the sheltered one. The boxes
hardly touch.

## Step: Are the residuals normal?

A **residual** is what is left of a value when the mean of its group is taken off. All residuals together should look
like one normal sample. Here they do (p = 0.86).

You can also test each group by itself. But with small groups each test sees too little. The residuals put all
120 values to use.

## Step: Do the groups spread equally?

Bartlett's test finds no difference in spread (p = 0.86).

## Step: What do four pictures say?

- **Residual plot.** The dots should lie evenly around the line at 0, with the same height at every predicted value.
- **Q-Q plot.** Near the line means normal.
- **Location-scale plot.** The spread again. It should not grow from left to right.
- **Cook's distance.** How much would the model change if this one bird were left out? A bar near 1 or far above all
  others asks for a second look. Here the largest is below 0.1.

Many people look only at these pictures and do no tests on them. That is reasonable: with little data a test misses
real trouble, and with much data it complains about trifles.

## Step: Does the shore make a difference?

The table splits all the variation in two: what the shore explains, and the rest. Each part is divided by its degrees of
freedom. The ratio of the two is *F* = 150.8. If the shore did not matter, *F* would be near 1.

> A one-way ANOVA showed that the mean feeding rate differs between the shores (F = 150.8 with 2 and 117 degrees of
> freedom, p = 4.1e-33).

## Step: Which groups differ?

ANOVA says that something differs, not what. The course shows the next step on a made-up set. **Tukey's test**
compares every pair and corrects the p-values for the number of pairs.

Samples 1 and 2 do not differ (p = 0.55). Sample 3 differs from both (p = 0.0000005 and 0.00002).

## Step: Does the food change a lobster's weight?

The course's exercise. Two things point in different directions here:

- One group of five animals fails the Shapiro-Wilk test (p = 0.04), but the residuals together pass (p = 0.39).
- In the last picture one lobster stands far above the others: number 12, much heavier than the rest of its group. Its
  Cook's distance is 0.48. That is a reason to check the notes about this animal, not to throw it out.

So the ANOVA is acceptable, with some doubt. It finds no difference (p = 0.23), and none of the pairs differs either.
The [next lesson](../05-kruskal-wallis/) tests the same lobsters without the normal curve.

## Step: Are these the numbers of the course?

29 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Many t-tests instead of one ANOVA.** With three pairs the chance of a false alarm is already up to 14%, not 5%.
- **Tukey's test although ANOVA found nothing.** It adds nothing then, and tempts you to pick the smallest p-value.
- **Checking the values instead of the residuals.** Groups with different means look odd in one heap, though all is well.
