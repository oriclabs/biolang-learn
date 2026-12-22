# How sure can a sample make us?

**The question.** Sixty adults weigh 173.3 lbs on average, and 18 lbs more than they would like. What
do they tell about everyone else?

**Why it matters.** Nearly every number in biology and medicine comes from a sample. Another sample
would have given another number. A confidence interval says how far off it may be, and a hypothesis
test whether chance alone explains it.

**The goal.** Follow the fourth chapter of OpenIntro's biostatistics book. Here the whole population
is known, 20,000 adults, so you can take thousands of samples and see what one sample can and cannot
say.

## What you will learn

- Why the means of samples vary, and how the standard error measures it.
- How to build a confidence interval, and what "95% confident" means.
- How to test a hypothesis in five steps, and what a p-value is and is not.
- How intervals and tests give the same answer.
- When a one-sided test is fair, and which two errors a test can make.

## Data

| File | What it holds |
|---|---|
| `cdc.csv` | 20,000 adults from a US health survey of 2000: weight, desired weight, height and more |
| `cdc.samp.csv` | A random sample of 60 of them |
| `nhanes.samp.adult.csv` | 135 adults from the NHANES survey, with BMI and hours of sleep |
| `blue_eggs_data.R` | Colour of collared flycatcher eggs in 70 nests, and more about the nests |
| `bdims.csv`, `thanksgiving_spend.csv`, `age_at_mar.csv`, `gifted.csv` | Heights, spending, ages at first marriage, and gifted children with their mothers' IQ |

`blue_eggs_data.R` is an R data file, in spite of its name.

## Step: Take a sample from a population.

The 20,000 adults stand for the **population**. Their mean weight, 169.7 lbs, is a fixed number that a
study would not know. The 60 are the **sample**, and their mean of 173.3 lbs is a **point estimate**
of it. The men in the sample weigh 22.8 lbs more than the women, a point estimate of that difference.

## Step: Watch sample means vary.

The first plot takes a new sample for each size from 1 to 500. Small samples land far from the
population's mean (red); large ones stay close.

Now keep the size at 60 and take many samples. The histogram of their means shows the **sampling
distribution**. The gray bands reach 1, 2 and 3 standard errors to each side, which the next step
explains.

The weights themselves are skewed, yet their means are nearly normal: the points of the Q-Q plot
follow the line, apart from a slight bend at the top. This is the **Central Limit Theorem**: with at
least 30 independent observations and no strong skew, the mean of a sample is close to normal.

With 200 adults in each sample the means crowd closer to the middle.

(The book takes 100,000 samples for its large histogram, we take 10,000. Our samples may pick an
adult twice, which hardly matters among 20,000.)

## Step: Measure the standard error.

The **standard error** (SE) is the standard deviation of the sample means. Theory gives it without
any repeated sampling: σ / √n, with σ the population's SD.

| Samples | SD of their means | σ / √n |
|---|---|---|
| 10,000 of 60 adults | 5.133 | 5.174 |
| 1,000 of 200 adults | 2.819 | 2.834 |

A real study has one sample and does not know σ. It uses the sample's own SD: 49.03 / √60 = 6.33 lbs.

Don't mix up the two. The SD says how much *people* differ; the SE how much *means* differ.

## Step: Build a confidence interval.

A normal value lies within 1.96 SDs of its mean 95% of the time. So the interval from 1.96 SEs below the
sample mean to 1.96 above holds the population's mean for 95% of all samples:

173.3 ± 1.96 × 6.33 = 160.89 to 185.71 lbs.

The plot shows the intervals of 25 samples. Two of them (red) miss the true mean. Of all 10,000
intervals 9,468 hold it, 94.7%.

That is what "95% confident" means: the *method* works for 95% of samples. It does not say that 95% of
people weigh 161 to 186 lbs, and nobody can tell from one sample whether its own interval is one of the
red ones.

For the 31 women the interval is 141.93 to 182.58. (The book prints 149.85 to 174.67, which uses the SE
of all 60 adults by mistake.)

## Step: Change the confidence level.

The number of SEs, the **critical value** z, depends on the confidence wanted: `qnorm(1 - (1 - level) / 2)`.

| Level | z | Interval (lbs) |
|---|---|---|
| 50% | 0.674 | 169.03 to 177.57 |
| 95% | 1.960 | 160.89 to 185.71 |
| 99% | 2.576 | 156.99 to 189.61 |

More confidence costs precision. An interval that is always right would have to hold every weight.

A **one-sided** interval puts the whole remaining share on one side, so z for 95% is 1.645. We are 95%
confident that the mean weight is at least 162.89 lbs, and 99% confident that it is at most 188.03.
(The book prints 163.89 for the first; 173.3 − 1.645 × 6.33 is 162.89.)

## Step: Estimate the average BMI.

Look at the data before you trust an interval. The histogram of BMI has one value of 69.0, far from all
others and probably an error of recording. As the book does, we leave it out and say so.

The other 134 adults have a mean BMI of 28.8, with a 95% interval of 27.7 to 29.9. The whole interval
lies above 25, where the World Health Organization's category "overweight" starts.

An interval is only as good as the sample. If the people were not picked at random, there is no
population that it describes, however easy the arithmetic.

## Step: Test a hypothesis in five steps.

Do people on average weigh what they would like to weigh? For each person, take weight minus desired
weight.

1. **Hypotheses.** The null hypothesis H₀: the population's mean difference is 0. The alternative H_A:
   it is not 0.
2. **Significance level.** α = 0.05, chosen before looking at the data.
3. **Test statistic.** How many SEs the sample mean lies from the claimed value:
   t = (18.2 − 0) / (33.46 / √60) = 4.22.
4. **p-value.** The probability of a mean this far away or farther, **if H₀ is true**: 0.000025.
5. **Conclusion.** p is below α, so reject H₀: people weigh more than they would like, on average.

A two-sided test counts both ends of the curve, a one-sided test only the end that H_A names.

Had the mean been 7 lbs, t would be 1.62 and p 0.105. That could well be chance.

A p-value is not the probability that H₀ is true. It is computed as if H₀ were.

## Step: Test the mercury in tuna and the hours of sleep.

**Tuna.** Fish with more than 0.50 ppm of mercury should not be eaten. In 23 bluefin tuna from New
Jersey the mean was 0.52 ppm with an SD of 0.16. With t = 0.599 and p = 0.549 the data don't show a
mean other than 0.50. That is *not* proof that it is 0.50, just as "not guilty" is not proof of
innocence.

The gray ends of the plot are the **rejection region**: t would have to fall there for p < 0.05.

**Sleep.** Do adults sleep less than 7 hours? The mean of 135 is 6.90, so t = −0.864 and the area to the
left is p = 0.194: not enough evidence. For the opposite claim, *more* than 7 hours, p is the area to
the right, 0.806. The alternative decides the side, not the smaller area.

(The book first computes t = −0.836 from rounded numbers, with p = 0.201, and later uses −0.864.)

With only 23 fish, the normal curve makes p a little too small. The next chapter brings the
t-distribution, made for small samples.

## Step: Compare tests with intervals.

A two-sided test at α = 0.05 rejects a value exactly when the 95% interval leaves it out. For the tuna,
the book now takes 21 fish with a mean of 0.53: the interval is 0.462 to 0.598 ppm, and holds 0.50. Not
rejected, as before.

One-sided tests match one-sided intervals. We are 95% confident that adults sleep at most 7.09 hours.
That includes 7, so "less than 7" is not shown.

Report both: the p-value says how surprising the data are, the interval how large the effect may be.

## Step: Choose one side or two.

With t = 1.80 the two-sided p is 0.072 and the one-sided 0.036. The same data, two verdicts. In the plot,
1.80 lies beyond 1.645, where the one-sided region starts (light), but not beyond 1.96, where the two-sided one
starts (dark).

So use a two-sided test unless a result in the other direction would change nothing, and decide before
you see the data. In the 1980s a trial of drugs for heart rhythm tested only for benefit. The drugs were
found to kill far more patients than the placebo.

A test can go wrong in two ways:

| | H₀ not rejected | H₀ rejected |
|---|---|---|
| **H₀ is true** | correct | **Type I error** |
| **H₀ is false** | **Type II error** | correct |

α is the rate of type I errors. The 10,000 samples show it: testing each at 0.05 against the population's
true mean rejects 532 times, 5.3%. A smaller α makes fewer such errors, but misses more real effects.

## Step: Practise on more samples.

The book's exercises use six more samples. Look at each histogram first: is the sample large enough for
its skew? Then read its line in the table.

- A nest with a chroma of 0.63 is 1.9 SDs above the mean, high but not extreme. Compare a single nest with
  the SD, not with the SE.
- Spending is skewed, but with 436 people the interval of $80.30 to $89.11 holds up. It is about the
  *average* of all adults, not about 95% of them.
- With 5,534 women the interval for the age at first marriage is only 23.3 to 23.6 years.
- Mothers of gifted children have a mean IQ of 118.2. Against 100, t = 16.76: chance does not explain that.

## Common mistakes

- **Reading an interval as the range of the data.** It is about the mean.
- **Calling a large p-value proof of H₀.** It only says that the data don't contradict it.
- **Calling a small p-value an important effect.** With enough people, a tiny difference has one too.
- **Switching to a one-sided test** once the two-sided p turns out to be 0.07.
- **Dividing by n in place of √n.** To halve the standard error takes four times the sample.

## Your own data

Give `interval` the mean, SD, size and level of your sample, and `test` the claimed value and the side.
Both use the normal curve, so have at least 30 independent values, more if they are skewed. With fewer, use
the t-distribution of the next chapter.

## Exercises

1. How large must a sample of adults be for a standard error of 2 lbs, with an SD of 40.08 lbs?
2. The mean pulse of 80 patients is 74.6 with an SD of 11.2. Give a 90% confidence interval.
3. Test whether the mean pulse of these patients differs from 72. What is the p-value?
