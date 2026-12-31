# Same people, two times: what changed?

**The question.** The blood of twenty women was drawn in the morning and in the evening. Does the level of the
hormone cortisol change over the day?

**Why it matters.** Before and after, left and right, treated half and untreated half: such values come in pairs.
Women differ a lot from each other. If each is compared with herself, these differences drop out.

**The goal.** Turn pairs into one list of changes, test them, and see what to do when no standard test fits.

## What you will learn

- Why a paired test is a one-sample test of the differences.
- That the normal shape is needed of the differences, not of the two groups.
- When the Wilcoxon signed rank test can take over.
- How a permutation test gives an answer without any curve.

## Data

Cortisol of 20 women in the morning and the evening, in nmol/l, and the length of a front and a hind leg of ten
deer, in cm.

## Step: How does cortisol change over the day?

The evening box lies lower: 197 against 313 nmol/l on average. This plot shows two groups, though, and does not say
which dots belong to the same woman.

## Step: What changes in each woman?

Take the morning value off the evening value of each woman. Now there is one list of 20 changes, and the question
has become the one of the [first lesson](../01-one-sample/): is their mean 0? The plot with the lines shows it
best. Most lines go one way, and a few women go against it.

## Step: Does the mean change?

*t* = -5.18 with 19 degrees of freedom, p = 0.00005. The level falls by 116 nmol/l, with 95% confidence by 69 to 163.

> A paired t-test showed that the cortisol level of adult women is lower in the evening (197 nmol/l) than in the
> morning (313 nmol/l), p = 0.00005.

Had we forgotten the pairs, Welch's t-test would have given *t* = -4.54 with a similar p-value. Here pairing helps
little, because a woman's morning value tells little about her evening value (their correlation is 0.24). In data where the two
values of a pair go together, the gain is large. The deer below show that.

## Step: May the test be used here?

The changes should be normal, not the morning or evening values. The Shapiro-Wilk test gives p = 0.12 and the dots
stay near the line. Good enough for 20 values.

## Step: What do the ranks say?

The Wilcoxon signed rank test puts the changes in order of size, whatever their sign, and adds up the ranks of those that
went up. The sum is 13, out of 210. With no change over the day, about 105 would be expected. p = 0.00017.

## Step: Are the front and hind legs of deer equally long?

The course's last exercise has a trap. The hind legs are 3.3 cm longer on average, and eight lines out of ten go that way.
But the ten differences are not normal (p = 0.02), so the t-test is in doubt. They are not symmetric either, which the
Wilcoxon test needs. The course stops here, and says that a permutation test would work.

It takes a few lines. Suppose that front and hind legs are equally long. Then the sign of each difference is
chance: +5 could as well be -5. Ten deer give 2¹⁰ = 1,024 ways to set the signs. Count in how many of them the
sum is as far from 0 as the real one. That share **is** the p-value: no normal curve, no table.

It is 16 of 1,024, so p = 0.016. The t-test says 0.008, half of that: the doubt about it was justified, though both
lead to the same answer here. The hind legs are longer.

## Step: Are these the numbers of the course?

14 numbers that the course prints, beside ours. All agree. The permutation test is our addition.

## Common mistakes

- **Mixing up the order of the pairs.** The first morning value must belong to the first evening value. Join by the
  person's number if the file is not sorted.
- **Checking the two groups for a normal shape.** Only the differences matter.
- **Treating two halves of one leaf as two leaves.** They are a pair.
