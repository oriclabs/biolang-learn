# What does a plot show that a test hides?

**The question.** A test returns a p-value even when the data are broken or shaped in a way it does not expect. How do you notice?

**Why it matters.** Failed experiments, typing errors and odd distributions are common. A table of means does not show them. A plot often does, in a second.

**The goal.** Follow the chapter on exploratory data analysis with three kinds of plot: the quantile plot, the boxplot and the scatter plot.

## What you will learn

- How to read a quantile plot, and what fat tails look like.
- What a boxplot shows and what it hides.
- What a correlation says, and how to predict with it.
- When mean and SD describe data badly.

## Data

| File | What it holds |
|---|---|
| `father.son.rda` | Heights of 1,078 fathers and their grown sons, in inches |
| `exec.pay.rda` | Pay of 199 chief executives in the USA in 2000, in units of $10,000 |

## Step: Compare the heights with a normal curve.

Are the heights of the fathers normal? Compare **quantiles**. The 10th percentile is the height that 10% of the men don't reach: 64.30 inches. A normal curve with the same mean and SD would have it at 64.17.

The plot does this for 100 percentiles. If the points lie on the line, the curve fits. They do, but for the few tallest men.

## Step: See the plot for numbers that are normal.

A quantile plot can also use every value (first plot). It is drawn against a normal curve with mean 0 and SD 1, so the slope of the line shows the SD.

How straight is straight enough? The second plot shows 1,000 numbers drawn from a real normal curve. Even their ends stray a little from the line. Don't worry about the last few points.

## Step: Recognize fat tails.

These four samples come from t-distributions. With 3 degrees of freedom the left end falls below the line and the right end rises above it. That means more extreme values than a normal curve has: **fat tails**.

With 30 degrees of freedom it is nearly normal.

| Degrees of freedom | Values beyond 3, of 1,000 |
|---|---|
| 3 | 55 |
| 6 | 30 |
| 12 | 12 |
| 30 | 3 |

## Step: Look at data that are not normal.

Now the pay of 199 chief executives. Almost all sit in the first bar, and a few earn far more. The quantile plot bends sharply upwards.

The mean is 59.9, or $599,000, and the SD 207. These two numbers mislead. The median is only 27. In normal data 68% lie within one SD of the mean, here it is 98%.

## Step: Draw a boxplot.

A **boxplot** suits such data. The box holds the middle half, from 14 to 41.5, and the thick line is the median. The whiskers reach to the last value within 1.5 box lengths of the box. All others are single points: here 24.

(The course measures the 1.5 box lengths from the median. Its own plot, like every program, measures them from the ends of the box.)

The axis stops at 400, as in the course. Three points lie above it and are missing, the largest at 2,510. Always check what an axis cuts off.

## Step: Plot two measurements against each other.

Each point is a father and his son. Tall fathers tend to have tall sons, but the cloud is wide.

The **correlation** puts this in one number: 0.50. It is 1 when all points lie on a rising line, and 0 when there is no straight trend.

## Step: Guess the height of a son.

Without knowing anything, guess the mean of all sons: 68.68 inches. What if the father is 72 inches tall?

Take only the sons of such fathers. This is **stratification**, and the boxplots show it for each inch. Their mean is 70.68 inches: taller than average, but shorter than their fathers.

A father of 72 inches is 1.57 SDs above the mean. (The course says 1.75, probably two swapped digits.) His son is on average not 1.57 SDs above the mean, but only 0.50 times as much. That predicts 70.90 inches, close to 70.68. Francis Galton called this **regression to the mean**.

## Step: Look at single strata.

The pairs follow a *bivariate* normal distribution if the sons are normal within each stratum. The four plots show that they are, more or less.

Knowing the father helps, but not much. The SD of all sons is 2.81 inches. Within a stratum the theory says 2.44, and three of the four have 2.30 to 2.35. The shortest fathers' group has 2.91, from only 36 sons.

## Step: Find the line through the averages.

Measure both heights in SDs from their means. The mean of the sons then rises by 0.50 for each SD of the father. So the **regression line** has the correlation as its slope. The points at the ends stray, because few men stand behind them.

You may read that the father's height "explains 25% of the variance". That is 0.50 squared. It makes sense only for data like these, close to bivariate normal.

(The book's formula for this distribution lacks a minus sign in the exponent.)

## Common mistakes

- **Testing first, plotting later.** Look at the data first.
- **Reporting mean and SD for skewed data.** Use the median and quartiles.
- **Judging a quantile plot by its last points.** They always stray.
- **Reading a correlation as a cause.**
- **Trusting a correlation without its plot.** The next lesson shows one of 0.99 that means nothing.

## Your own data

Start with a histogram or a boxplot for each group, and a scatter plot for each pair of measurements. For a quantile plot, sort your values and plot them against
`qnorm((i + 0.5) / n)`, as `qq_points` does here.

## Exercises

1. How tall do you expect the son of a father of 64 inches to be, by the correlation?
2. Take the base 10 logarithm of the pay, leaving out zeros. What share of the values then lies within one SD of the mean?
