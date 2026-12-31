# Permutation tests

**The question.** Is the difference between two groups larger than chance would make it?

**Why it matters.** Many tests assume bell-shaped data, or answer only questions about means. A permutation test assumes less and works for any measure you can compute.

**The goal.** Test a difference of means, of spreads and of shares by shuffling labels, and then get exact answers by going through every possible split.

## What you will learn

- What shuffling the labels has to do with chance.
- How to test a measure that has no ready-made test.
- Why values equal to yours must be counted.
- How many shuffles are enough.

## Data

Two small files. The first has the weights of 24 mice, half of them on a high-fat diet. The second has 24 rats on a turning wheel, half of them given a drug that relaxes muscles. The time ends at 300 seconds.

The lesson follows a chapter of the [resampling course](https://cambiotraining.github.io/stats-resampling/materials/resampling-practical-permutation-single.html) of the University of Cambridge. The steps "Go through every split" and "Ties count" are ours.

## Step: Look at the two groups

The mice on the high-fat diet seem heavier, but the groups overlap.

## Step: How large is the difference?

The means differ by 3.02 grams. We also note the interquartile range, the width of the middle half: 5.04 and 5.49 grams.

## Step: Shuffle the labels

Suppose the diet does nothing. Then the labels "control" and "high fat" mean nothing, and any other way to hand them out would have been as likely.

So we hand them out at random, measure the difference, and repeat this 1,000 times. The histogram shows what chance alone can do. The blue line is what we saw.

49 of 1,000 shuffles are at least as far from 0. The course found 51 with R and 50 with Python. The numbers change with each run, since the shuffles are random.

## Step: Go through every split

There are 2,704,156 ways to split 24 mice into two groups of 12. A computer can try all of them in seconds, and then nothing is left to chance.

In 141,760 of them the difference is at least 3.02 grams. The exact p-value is 0.0524. BioLang, R and Python must agree here to the last digit, and they do.

## Step: Compare something other than the mean

Does the diet change how much the weights vary? No common test asks this about the interquartile range. Here we only swap the measure.

The exact p-value is 0.81, so these mice give no sign of it. The course found 0.803 and 0.808 with 1,000 shuffles.

## Step: Choose a measure that fits the data

All 12 control rats stayed on the wheel for the full 300 seconds. With the drug 7 of 12 did.

The median is useless here, as it is 300 in both groups. The share of rats that stayed is a better choice: 100 percent against 58.

## Step: Ties count

19 rats stayed. Whatever the split, at least 7 of them fall into each group. So no split can give a difference larger than the one we saw.

If we count only larger differences, as the course does, we get 0. That would be a p-value of 0, which no test can give. Splits **as far** as ours must count too: 100,776 of them, so p = 0.037. This is Fisher's exact test.

With random shuffles add 1 to both numbers, (count + 1) / (shuffles + 1). The split we saw is one of the possible ones.

## Step: How many shuffles are enough?

With 1,000 shuffles a p-value near 0.05 is uncertain by about 0.7 percentage points, and with 10,000 by about 0.2. Ten times the precision needs a hundred times the shuffles.

The course names 276 as the number of splits. That is the number of pairs among 24 animals. Two groups of 12 can be formed in 2,704,156 ways, so more than 276 shuffles are useful.

## Exercises

1. Test the difference of the medians of the mice over all splits. What is the p-value?
2. What p-value does Welch's t-test give for the mean weights?
3. With three animals in each of two groups, what is the smallest p-value a two-sided test can give?

## Common mistakes

- Reporting p = 0 after a number of shuffles.
- Trying several measures and reporting the one with the smallest p-value.
- Shuffling animals that belong together, such as litters or pairs, as if they were independent.
