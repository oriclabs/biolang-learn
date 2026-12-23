# What if one number is wrong?

**The question.** Someone types 100 instead of 1.00, once in a hundred measurements. How much harm does it do?

**Why it matters.** A scratch on a chip, a bubble in a tube or a typing error can give one absurd value. Such values are called **outliers**. Means, SDs, correlations and t-tests are all sensitive to them.

**The goal.** Follow the chapters on robust summaries and rank tests: spoil good data on purpose and see which methods survive.

## What you will learn

- How one value can ruin a mean, an SD and a correlation.
- What the median, the MAD and ranks do about it.
- Why ratios are analysed as logarithms.
- How the Wilcoxon test works.

## Data

There is no file. The program draws random numbers, the same as R does.

## Step: Make one mistake in a hundred.

Take 100 numbers from a normal curve with mean 0 and SD 1. Then replace the 23rd by 100.

The boxplot shows it at once. The mean becomes 1.108 and the SD 10.03. Both describe neither the 99 good values nor the bad one.

## Step: Use the median and the MAD.

The **median** is the value in the middle. The **MAD** is its partner for the spread: the median distance from the median, times 1.4826 so that it equals the SD for normal data.

| | Before the mistake | After it |
|---|---|---|
| Mean | 0.109 | 1.108 |
| Median | 0.114 | 0.168 |
| SD | 0.898 | 10.029 |
| MAD | 0.870 | 0.886 |

It makes no difference to them whether the wrong value is 100 or a million. Such summaries are called **robust**.

## Step: Make two mistakes in one row.

Now 100 pairs of numbers that have nothing to do with each other. Their correlation is about 0. Then a mistake in the 23rd row makes both values large, 100 and 84.

The correlation jumps to 0.99. One row of a hundred made it. Without that row it is −0.001.

## Step: Replace values by ranks.

Replace each value by its place in the order: 1 for the smallest, 100 for the largest. The outlier becomes just number 100, one step above number 99.

The correlation of the ranks is **Spearman's correlation**. It is 0.066, as it should be for unrelated numbers.

Why not always use robust methods? If the data are clean and normal, they use the information less well, and you need somewhat more data for the same certainty.

## Step: Take the log of ratios.

Gene expression is often reported as a ratio, such as treated to untreated. Here are 100 ratios of random numbers, with no effect at all. Yet their mean is 1.57, which looks like an increase of 57%.

The reason: decreases are squeezed between 0 and 1, while increases run from 1 to infinity. 1/32 lies close to 1, and 32 lies far from it.

On a **log scale** both are equally far, 5 steps down or 5 steps up. The mean of the logs is −0.02: no effect. So always analyse ratios as logs, usually with base 2.

## Step: Test with ranks.

Draw two samples of 25 numbers from the same normal curve. Then set two values of the first sample to 5 and 7. (The course's text says one in each sample, but its code changes two in the first.)

| Test | Before the mistakes | After them |
|---|---|---|
| t-test | 0.159 | 0.044 |
| Wilcoxon | 0.307 | 0.131 |

The t-test now reports an effect that does not exist. The **Wilcoxon test**, also called Mann-Whitney, works on ranks and does not.

It moved too, though. Ranks limit the harm of an outlier, but they can't undo it. And the course says openly that it picked the random numbers to make the point.

## Step: See what the ranks do.

On the left are the values, on the right their ranks. The two outliers are now only the two highest of 50.

The small numbers say how many values of the second sample lie below each value of the first. Their sum is the test statistic, W = 391. Of the 625 pairs you expect half, 312.5, if there is no difference.

Is 391 far from that? The normal curve gives Z = 1.52 and p = 0.128, close to the exact 0.131.

## Common mistakes

- **Deleting outliers because they are inconvenient.** Find out what happened first. An extreme value can be the discovery.
- **Reporting a correlation without looking at the plot.**
- **Averaging ratios.** Average their logs.
- **Picking the test after seeing both p-values.** Decide before.
- **Taking the Wilcoxon test for a test of medians.** It asks whether values of one group tend to be larger than those of the other.

## Your own data

`median(x)` and `mad(x)` replace `mean(x)` and `stdev(x)`. `spearman(x, y)` gives the rank correlation with its p-value, and `wilcoxon(a, b)` the rank test. If mean and median differ much, look at the plot.

## Exercises

1. In the first example, set the 23rd *and* the 24th number to 100. What are the median and the MAD now?
2. What does the t-test give for the two samples if you replace the two wrong values by 50 and 70 instead of 5 and 7?
