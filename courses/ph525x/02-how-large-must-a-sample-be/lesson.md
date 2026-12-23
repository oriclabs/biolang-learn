# How large must a sample be?

**The question.** The last lesson replaced ten thousand experiments by a normal curve. When may you do that?

**Why it matters.** Most tests in biology rely on it. If it fails, their p-values are wrong, and nothing on the screen tells you.

**The goal.** Follow the chapter on the central limit theorem in practice. Take many samples of 3, 12, 25 and 50 mice and compare them with the
theory.

## What you will learn

- What the central limit theorem says, and what it does not say.
- How the spread of a mean shrinks as samples grow.
- How to read a quantile plot.
- Why three mice per group are too few for the normal curve.

## Data

| File | What it holds |
|---|---|
| `mice_pheno.csv` | Weights of 846 mice of both sexes on chow or high-fat food, 5 of them missing |

## Step: Take all mice as the population.

Use the females: 225 on chow and 200 on high-fat food. Treat them as everyone there is. The true difference between the diets is then known: 2.376 g.

The SD of a whole population divides by n. The usual SD, for a sample, divides by n − 1. With 225 mice you hardly see it: 3.416 and 3.424.

## Step: Repeat an experiment ten thousand times.

The **central limit theorem** says: the mean of a large random sample follows a normal distribution, whatever the population looks like. Its SD is the
population's SD divided by √n. This SD of a mean is called the **standard error**.

What is large? Try it. Take n mice of each diet, note the difference of the means, and repeat it 10,000 times, for n = 3, 12, 25 and 50.

Each panel is a **quantile plot**. It puts the sorted differences against those that a normal curve would give. If the points lie on the line, the curve
fits. It does in all four panels, even with 3 mice. These weights are close to normal to begin with. Strongly skewed values would need larger samples.

## Step: Compare the spread with what theory says.

| Mice of each diet | SD of the differences | Theory |
|---|---|---|
| 3 | 3.520 | 3.530 |
| 12 | 1.724 | 1.765 |
| 25 | 1.150 | 1.223 |
| 50 | 0.756 | 0.865 |

Four times as many mice halve the spread. The theory is √(σ₁²/n + σ₂²/n).

But for 50 mice the theory is 13% too large, and the course does not say why. The formula assumes that a mouse goes back before the next one is picked. Here nobody is weighed twice.
A sample of 50 from 200 mice already holds a quarter of them, so it can't be far off. With a factor for this, 1 − (n − 1)/(N − 1), the theory gives 0.755.

Real populations are far larger than your sample, and then you can forget the factor.

## Step: Divide by the estimated standard error.

In a real study you don't know the population's SD. You estimate it from the sample, and the estimate is itself a random number.

So divide each difference by its *estimated* standard error. The same quantile plots now tell another story. With 3 mice the points leave the line at
both ends. With 12 they still do a little, with 25 and 50 hardly.

Three mice give a poor estimate of the spread. Sometimes it is far too small, and the ratio gets huge.

## Step: Count how often the normal curve would be wrong.

With 3 mice the ratios run from −10.0 to 12.5. A normal curve would never give such values.

Now a count that the course does not make. Take both groups from the chow mice, so that there is nothing to find. The normal curve says that 5% of the ratios lie beyond
±1.96.

| Mice in each group | Beyond ±1.96 |
|---|---|
| 3 | 11.7% |
| 12 | 5.5% |
| 25 | 4.0% |
| 50 | 2.8% |

With 3 mice you would report an effect that is not there more than twice as often as you think. With 50 it is less than 5%, once more because
the samples are a large part of the 225 mice.

## Common mistakes

- **Expecting normal data.** The theorem is about the mean, not about the single values. More mice don't make skewed weights normal.
- **Taking 30 as a law.** It is a rule of thumb. Skewed data need more, nearly normal data fewer.
- **Using the normal curve for tiny samples.** Use the t-distribution, the subject of the next lesson.
- **Mixing up SD and standard error.** The SD describes the mice, the standard error describes your mean.

## Your own data

Look at the distribution first. With a few dozen values or more per group and no extreme outliers, the normal curve is close. With fewer use `ttest`. To see how your own kind of data
behaves, sample from a large old data set of the same kind, as here.

## Exercises

1. What does the theory give for the SD of the difference with 100 mice of each diet, with and without the factor for mice that are not put back?
2. How many mice of each diet does it take to bring the theory's SD below 1 g (without the factor)?
