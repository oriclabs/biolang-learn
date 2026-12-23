# How sure is an average?

**The question.** Thirty mice weigh 24.03 g on average. How far may the true mean be from that?

**Why it matters.** A p-value says whether there is an effect, not how large it is. With enough mice, even a microgram gets a tiny p-value. A **confidence interval** shows both the size and
how sure you can be of it.

**The goal.** Follow the chapter on confidence intervals: build one, then build thousands and count how many are right.

## What you will learn

- How to build a 95% interval, and what the 95% refers to.
- Why small samples need the t-distribution.
- How to read a p-value from an interval.

The biostatistics lesson *How sure can a sample make us?* introduces intervals on survey data. Here you check their promise.

## Data

| File | What it holds |
|---|---|
| `mice_pheno.csv` | Weights of 846 mice of both sexes on chow or high-fat food |
| `femaleMiceWeights.csv` | Weights of 24 female mice, 12 on each food |

## Step: Take a sample of 30 mice.

All 225 female mice on chow weigh 23.893 g on average. This is the number we look for, and in a real study you don't know it.

A random sample of 30 has a mean of 24.033 g and a standard error of 0.688 g.

## Step: Build the interval.

95.45% of a normal curve lies within 2 SDs of its middle, and exactly 95% within 1.96. So in 95% of all samples the mean is at most 1.96 standard errors away from the true mean.

Turn it around: from the sample's mean go 1.96 standard errors to each side. That gives 22.685 to 25.380 g. The true mean is inside.

## Step: Repeat it 250 times.

The 95% is not about this one interval. The true mean is inside it or not. It is about the *method*: 95% of the intervals built this way hold the true mean.

The plot shows 250 samples of 30 mice, a line for each interval. The vertical line is the true mean. Orange intervals miss it. 243 of 250 hold it, or
97%. You expect about 238, and chance does the rest.

## Step: Try it with 5 mice.

The same recipe with 5 mice: the intervals are wider, and still 28 of 250 miss. Only 222 hold the true mean, 89% instead of the promised 95%.

With 5 mice the SD is often estimated too small, and then the interval is too short.

## Step: Use the t-distribution.

The t-distribution allows for this. With 5 mice it has 4 degrees of freedom, and 1.96 becomes 2.776. The intervals are 42% longer, and now 240 of 250 hold the true mean.

Shorter intervals look better, but they are no use when they break their promise.

## Step: Count ten thousand intervals.

250 are few. The course stops there; here are 10,000 of each kind.

| Sample | Limit | Hold the true mean |
|---|---|---|
| 30 mice, normal curve | 1.960 | 95.4% |
| 5 mice, normal curve | 1.960 | 87.2% |
| 5 mice, t-distribution | 2.776 | 95.0% |
| 30 mice, each put back before the next pick, t-distribution | 2.045 | 95.2% |

The first line looks fine only by luck. The normal limit makes the intervals a little too short, but 30 of 225 mice are a large share of the population,
which makes the means less variable. The two errors cancel.

## Step: Read a p-value from an interval.

Back to the two diets with 12 mice each. The 95% interval for the difference is −0.043 to 6.085 g. It includes 0, so the p-value must be above 0.05. It is 0.053.

The 90% interval, 0.487 to 5.555 g, does not include 0. So the p-value is below 0.10.

Interval and p-value come from the same numbers. But the interval also says that the gain may be nearly nothing or as much as 6 g. Report it.

## Common mistakes

- **Saying "the true mean is in here with 95% probability".** The 95% belongs to the method, over many samples.
- **Reading an interval as the range of the mice.** Single mice weigh far less and far more. It is about the mean.
- **Using 1.96 for small samples.**
- **Stopping at "it includes 0".** Look at how large the effect could be.

## Your own data

`ttest(a, b).confidence_interval` gives the 95% interval of a difference, and `{confidence: 0.9}` another level. For one mean go
`qt(0.975, n - 1)` standard errors to each side.

## Exercises

1. What is the 99% confidence interval for the first sample of 30 mice, with the t-distribution?
2. With 12 mice, how many percent longer does the t-distribution make a 95% interval than the normal curve?
