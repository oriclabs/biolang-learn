# How many mice do you need?

**The question.** High-fat food makes mice about 10% heavier. How often does an experiment find that out?

**Why it matters.** Too few animals, and you miss a real effect: the animals were used for nothing. Too many, and more were used than needed. Ethics
boards and funders ask for this number.

**The goal.** Follow the chapter on power calculations. Run thousands of experiments on real weights, then compare them with the formula.

## What you will learn

- The two errors a test can make.
- What power is, and what it depends on.
- Why a tiny p-value is not a large effect.
- How to report the size of an effect.

The biostatistics lesson *Is the difference between groups real?* plans a clinical trial with the formula. Here you see the power happen.

## Data

| File | What it holds |
|---|---|
| `mice_pheno.csv` | Weights of 846 mice of both sexes on chow or high-fat food |

## Step: Miss a real difference.

Take the 225 females on chow and the 200 on high-fat food as the population. The true difference is 2.376 g, or 9.9%.

Now pick 5 mice of each diet and test them: p = 0.58. The test misses a difference that is there.

A test can be wrong in two ways:

- **Type I error**: it reports an effect that is not there. You choose how often: 0.05 means 1 in 20.
- **Type II error**: it misses an effect that is there. That happened here.

## Step: Measure the power of 12 mice.

**Power** is the share of experiments that find a real effect. To measure it, repeat the experiment 2,000 times and count the p-values below 0.05.

With 12 mice of each diet it is 21.6%. Four of five such experiments miss the effect of the diet.

## Step: Add more mice.

Do the same with 5, 10, 15 and up to 50 mice of each diet. Power grows from 8.4% to 81%. A common goal is 80%, and here it takes about 50 mice of each diet.

## Step: Be stricter.

What if you accept only smaller p-values, to report fewer false effects? Keep 30 mice and lower the limit, called **alpha**:

| Alpha | Power |
|---|---|
| 0.1 | 69.5% |
| 0.05 | 57.4% |
| 0.01 | 25.5% |
| 0.001 | 5.9% |
| 0.0001 | 1.2% |

You trade one error for the other. Only more mice reduce both. This matters when you test thousands of genes and must be strict.

(57.4% for 30 mice, and 54.2% in the step before: 2,000 experiments give the power to about ±2%.)

## Step: Watch p-values shrink.

Here are ten p-values for each sample size, on a log scale. With 10 mice they are anywhere, up to 0.94. With 200 all are below 0.0000003.

The diet did not get stronger. Whenever there is any difference, more mice make the p-value smaller, without end. So a tiny p-value says
"we are sure there is a difference", not "the difference is large".

With 200 mice, every mouse on high-fat food is in every sample. The ten p-values differ only by the choice of the chow mice.

## Step: Report the size of the effect.

So report how large the effect is, with an interval. One more experiment with 12 mice: 5.2% heavier, 95% interval −7.8% to 18.2%. The reader sees at
once how little these mice tell.

**Cohen's d** gives the difference in SDs: 0.34 in this experiment, 0.55 for all mice. It lets you compare effects measured in
different units.

## Step: Compare with the formula.

In practice you have no population to sample from. Guess the difference and the SD, and a formula gives the power. With d = 0.55:

| Mice of each diet | Counted | Formula |
|---|---|---|
| 12 | 21.6% | 25.0% |
| 50 | 81.0% | 77.5% |

They are close but not the same. The formula assumes normal weights, equal spread and an endless supply of mice. These weights have different spreads and are a
little skewed, and 50 of 200 mice are a large share, which makes the means less variable.

For 80% power the formula asks for 53.2, so 54 mice of each diet.

## Common mistakes

- **Reading p > 0.05 as "no effect"** after an experiment that could hardly have found one.
- **Computing the power after the experiment from its own difference.** It only repeats the p-value in other words. Plan it before.
- **Hoping for a large effect in the plan.** Use the smallest difference that would matter.
- **Calling a tiny p-value a strong effect.**

## Your own data

Estimate the SD from earlier data and choose the smallest difference that matters. Then `power_t_test(difference / sd)` gives the number per group and
`power_t_test(difference / sd, 0.05, 0.8, {n: 12})` the power of 12. If your data are far from normal, simulate as here.

## Exercises

1. How many mice of each diet does the formula ask for if you want 90% power?
2. You can afford 20 mice of each diet. How large must the difference be, in SDs, for 80% power? Answer with two decimals.
