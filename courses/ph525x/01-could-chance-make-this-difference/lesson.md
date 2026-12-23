# Could chance alone make this difference?

**The question.** Twelve mice on high-fat food weigh 3 g more on average than twelve mice on normal food, called chow. Is it the
food, or were heavier mice picked by chance?

**Why it matters.** Any two groups of animals or patients differ a little, whatever you do to them. Before you believe in an effect, you must know how
large a difference chance makes on its own.

**The goal.** Follow the first chapter of *Data Analysis for the Life Sciences*: let chance make ten thousand differences, and see how
rare the real one is among them.

## What you will learn

- Why a mean from a sample is a random number.
- What the null hypothesis is, and how to see it.
- What a p-value counts.
- How a histogram and the normal curve describe many numbers in a few.

## Data

| File | What it holds |
|---|---|
| `femaleMiceWeights.csv` | Weights of 24 female mice, 12 on chow and 12 on high-fat food |
| `femaleControlsPopulation.csv` | Weights of 225 female mice, all on chow |
| `father.son.rda` | Heights of 1,078 fathers and their sons, in inches |

## Step: Compare the two diets.

The mice on chow weigh 23.81 g on average, those on high-fat food 26.83 g: 3.02 g or 13% more.

But look at single mice. One on high-fat food weighs 20.73 g, less than the average on chow. One on chow weighs 28.4 g, more than the
average on high-fat food. Other mice would have given another difference.

## Step: Weigh other mice.

Usually you can't repeat an experiment again and again. Here you can: the laboratory weighed 225 female mice, all on chow. Treat them as the whole
**population**.

Pick 12 of them and take the mean: 23.48 g. Pick 12 others: 25.13 g. And again: 23.72 g. The mean of a sample changes every time. It is a
**random variable**.

The population's own mean does not change. In a real study you never see it.

## Step: Let chance make the differences.

Suppose the diet does nothing. This is the **null hypothesis**. Then both groups are only two samples of the same population.

Do exactly that: pick 12 mice and call them "chow", pick 12 and call them "high-fat", and take the difference of the means. All of them ate chow, so
the difference is chance alone. The first time it is −0.24 g.

Repeat this 10,000 times. In 123 cases the difference is 3.02 g or more. That is 1.23%, and it is the **p-value**: how often chance alone makes a
difference at least as large as the one you saw.

So the diet probably has an effect. A p-value of 0.0123 does not say that the null hypothesis has a probability of 1.23%. It says how
surprising the data would be if it were true.

## Step: Describe many numbers by their distribution.

Ten thousand differences are too many to look at. A **distribution** describes them all at once.

Take the heights of 1,078 fathers. The list tells you little. The **cumulative distribution** (first plot) shows for each height a what share of the men
is that tall or shorter.

A **histogram** (second plot) counts the men in each inch. It is easier to read: most are 66 to 70 inches tall, and only 70 men are
taller than 72.

## Step: Watch the null distribution grow.

Now build a histogram by hand. The plot shows the first 100 differences without a diet. Each number is written above the
earlier ones that round to the same whole gram.

Values near 0 pile up. Values beyond 2 or −2 are rare. This pile is the **null distribution**.

## Step: Mark the difference of the diets.

Here is the histogram of all 10,000 differences, with the real one as a red line. Only a small part lies to the right of it: the 1.23% that you
counted.

This picture is what a p-value is. The rest of statistics on this page is about getting it without 225 spare mice.

## Step: Replace the simulation by a formula.

The histogram has the shape of a bell, the **normal distribution**. That shape is fixed by two numbers: its mean, here 0.0057, and its standard deviation,
here 1.356.

So the ten thousand differences are no longer needed. The normal curve with these two numbers says that 1.31% of the differences are larger than 3.02 g.
Counting gave 1.23%.

In a real study you know neither the mean nor the SD of the null distribution. The next lessons find them from the 24 mice alone.

## Common mistakes

- **Trusting one difference.** The next 24 mice give another one.
- **Reading the p-value as the chance that the null hypothesis is true.** It assumes that it is.
- **Counting one side without saying so.** Here only gains of 3.02 g or more were counted. Losses as large would about double the p-value.
- **Forgetting the seed.** Without `set_seed` each run picks other mice and prints other numbers.

## Your own data

You seldom have a population to sample from. Use the tests of the lessons that follow, or shuffle your own groups as in lesson 6. To repeat R's random numbers use
`set_seed(1, {generator: "R"})`. For your own work plain `set_seed(1)` is enough.

## Exercises

1. How often does chance alone make a difference of 2 g or more, in either direction? Use the 10,000 differences.
2. What share of the fathers is taller than 66 inches and at most 70?
