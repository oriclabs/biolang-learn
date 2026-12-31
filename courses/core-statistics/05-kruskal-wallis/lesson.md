# Three groups, and no normal curve

**The question.** Spider monkeys were rated for how rough they were to another monkey: one they knew well, one they
knew a little, or a stranger. Does familiarity matter?

**Why it matters.** Ratings are not lengths. The step from 0.2 to 0.4 may not mean the same as the step from 1.2 to 1.4. With
seven monkeys in each group no one can say what curve they follow. Ranks need neither.

**The goal.** Compare three groups by the ranks of their values, and find which pairs differ.

## What you will learn

- How the Kruskal-Wallis test works with ranks.
- What it still assumes.
- How Dunn's test compares the pairs, and why its p-values are corrected.

## Data

21 ratings of aggression, seven for each degree of familiarity, and the 18 lobsters of the
[lesson before](../04-anova/).

## Step: How rough are monkeys to those they know?

The median is 0.3 with a good acquaintance, 0.5 with a slight one, and 1.2 with a stranger.

## Step: What does the test assume?

No normal curve, but the groups should have about the same shape and spread. Otherwise a small p-value may come from the
shape and not from the middle. Levene's test sees no difference in spread (p = 0.89).

## Step: Does familiarity matter?

Put all 21 ratings in order, give them ranks from 1 to 21, and take the mean rank of each group. Without any effect all
three would be near 11. They are far apart, and *H* measures how far: 13.6, p = 0.001.

> A Kruskal-Wallis test showed that aggression between spider monkeys depends on how well they know each other
> (H = 13.6 with 2 degrees of freedom, p = 0.001).

## Step: Which groups differ?

**Dunn's test** compares the mean ranks of each pair. The last column corrects for having looked at three pairs, by the
method of Holm: the smallest p-value times 3, the next times 2, the largest as it is.

Strangers are treated more roughly than good acquaintances (p = 0.0003) and slight ones (p = 0.02). Between good and
slight acquaintances there is no clear difference (p = 0.16).

## Step: And the lobsters, by their ranks?

*H* = 3.26 and p = 0.20. The ANOVA gave p = 0.23. Both tests agree: 18 lobsters show no effect of the food. The doubt of the
last lesson did not matter.

## Step: Are these the numbers of the course?

13 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Calling it a test of medians.** It is one only if the groups have the same shape. In general it tells whether
  values of one group tend to be larger.
- **Reporting the p-value without a correction** after three comparisons.
- **Ranks to rescue data that are not independent.** Several ratings of the same monkey stay several ratings of the same
  monkey.
