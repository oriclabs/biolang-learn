# Is the effect of the diet real?

**The question.** You have 24 mice and one difference of 3.02 g. There is no population to sample from. What is the p-value?

**Why it matters.** This is the usual case. The **t-test** answers it from the sample alone, and it is among the most used tests in biology.

**The goal.** Follow the chapter on t-tests in practice: build the test by hand, first with the normal curve, then with the t-distribution.

## What you will learn

- How to estimate a standard error from the sample.
- What the t-statistic is.
- Why the normal curve makes the p-value too small here.
- What a p-value above 0.05 does not say.

The biostatistics lesson *Is the difference between groups real?* covers pairs, study size and ANOVA. This page stays with one test and takes it
apart.

## Data

| File | What it holds |
|---|---|
| `femaleMiceWeights.csv` | Weights of 24 female mice, 12 on chow and 12 on high-fat food |
| `mice_pheno.csv` | Weights of 846 mice of both sexes on both diets, 5 of them missing |

## Step: Read the weights.

Twelve mice on high-fat food are 3.021 g heavier on average than twelve on chow. If the diet did nothing, the difference would be 0 on average. How far
from 0 can chance take it?

## Step: Divide the difference by its standard error.

The mean of the 12 chow mice has a standard error of SD / √12 = 0.873 g. For a difference of two means, add the two variances and
take the root: √(s₁²/12 + s₂²/12) = 1.470 g.

The difference is 3.021 / 1.470 = 2.055 standard errors away from 0. This ratio is the **t-statistic**. It has no unit: grams or ounces give the same.

## Step: Ask the normal curve.

For large samples the ratio follows the normal curve. How often is it beyond 2.055 on either side? Add both tails: p = 0.0399.

That is below 0.05, so many would call it **statistically significant**. But is 12 a large sample?

## Step: See whether the weights follow a normal curve.

If the weights themselves are normal, the exact distribution of the ratio is known for any sample size. So look at the weights. In a
quantile plot normal values lie on the line. Both groups come close, but 12 points can't prove it.

## Step: Ask the t-distribution.

The **t-distribution** has thicker tails than the normal curve, because the SD is only estimated. How thick depends on the degrees of freedom, here 20.2.

The p-value is now 0.053. The mice are the same and the difference is the same, but it no longer passes 0.05. The 95% interval, −0.04 to 6.09 g, just includes 0.

Don't make much of 0.0399 or 0.053. No line in nature runs between them. Both say: the evidence is moderate.

## Step: Run the test on all mice.

Here the truth is known. With all 841 weighed mice the difference is 3.07 g, 95% interval 2.23 to 3.91, and p = 1.6 × 10⁻¹². The diet does make mice heavier.

So the 24 mice *missed* a real effect. A p-value above 0.05 does not mean "no effect". How often this happens is the subject of lesson 5.

One thing is hidden here. The course puts females and males together, and males are much heavier. Separately, females gain 2.38 g and
males 3.88 g, each measured with less noise from the other sex: the p-values are 4.9 × 10⁻⁸ and 8.1 × 10⁻¹⁴ with half the mice.

## Common mistakes

- **Using the normal curve for small groups.** It gave 0.0399 where 0.053 is right.
- **Reading p > 0.05 as proof of no effect.** This diet has one.
- **Treating 0.05 as a law of nature.** Report the p-value and the interval, not only "significant".
- **Mixing groups that differ,** such as the two sexes, without need.

## Your own data

`ttest(a, b)` gives Welch's test, which does not assume equal spread. Plot the values first. If you measured the same animal twice, use `ttest_paired(a, b)`.

## Exercises

1. If you had asked before the experiment only whether high-fat food makes mice *heavier*, what would the p-value of the 24 mice be?
2. By how many grams are males on chow heavier than females on chow, and what is the 95% interval?
