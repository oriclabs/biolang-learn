# When the answer is yes or no: logistic regression

**The question.** Finches on the Galapagos Islands have pointed or blunt beaks. Can you tell which from the length of the
beak?

**Why it matters.** Ill or healthy, alive or dead, present or absent: many answers have only two values. A straight line does
not fit them. A generalised linear model does.

**The goal.** See why the line fails, fit a logistic regression, turn its coefficients into probabilities, and use it for three data sets.

## What you will learn

- Why a linear model is wrong for a yes/no outcome.
- What a generalised linear model adds to a linear one.
- How to read the coefficients: log odds, odds and probabilities.
- How to use several predictors.

## Data

61 finches of the species *Geospiza fortis* with measurements of the beak, 728 people with a glucose test and a test for diabetes, and 54 roses
of two cultivars with or without aphids.

## Step: Which finches have a pointed beak?

Pointed beaks are longer. The second plot puts yes and no where they belong, at 1 and 0. There is nothing in between.

## Step: Why not a straight line?

You can fit one, and the result is odd. The line goes below 0 and above 1, and no probability can do that. The four pictures
object as well: the residuals lie on two slanted stripes.

## Step: How does the logistic model do it?

A generalised linear model has three parts:

- **A distribution** for the outcome. For yes and no it is the binomial one.
- **A linear predictor**, the same sum as in a linear model: b0 + b1 x length.
- **A link** between the two. Here it is the logit, the logarithm of the odds. It turns any number into a probability between 0 and 1.

The table looks like that of a linear model, with z in place of t. In place of sums of squares there are deviances: 84.5
without the length, 9.2 with it.

## Step: What do the coefficients say?

The linear predictor is -43.41 + 3.39 x length. Turn it into a probability with 1 / (1 + exp(-x)):

- 15 mm: 0.9994. Almost surely pointed.
- 10 mm: 0.00007. Almost surely blunt.

The exponential of a coefficient is an **odds ratio**. One millimetre more multiplies the odds of a pointed beak by 30.

## Step: Does one bird decide it all?

One bird has a large distance. It is one whose beak does not match its length. There is no reason to throw it away. Just know that it is there.

## Step: Who has diabetes?

The course's exercise. The higher the glucose, the more positive tests (p < 2e-16). At 150 the probability is 0.58. The course
rounds the slope from 0.0395 to 0.04 first, and gets 0.60. Round at the end, not at the start.

## Step: Where do aphids sit?

Two predictors, one number and one group. The cultivar matters (p = 0.002), and the number of buds not clearly (p = 0.10). The
interaction adds nothing (p = 0.73).

For a rose with 8 buds the model gives 0.40 for harmonie and 0.82 for mozart. The course has 0.52 for harmonie, because
0.267 was typed there for the coefficient 0.207.

## Step: Are these the numbers of the course?

27 numbers that the course prints, beside ours. All agree. Where the course calculates with rounded coefficients, so does the
table.

## Common mistakes

- **Reading a coefficient as a change of the probability.** It is a change of the log odds. What that does to the probability depends on where
  you start.
- **Taking an odds ratio for a ratio of risks.** They are close only when the outcome is rare.
- **Using the model outside its data.** Nobody measured a beak of 20 mm.
