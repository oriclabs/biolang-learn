# Counting fruits

**The question.** Does a plant that was clipped still bear as many fruits, and what do nutrients change?

**Why it matters.** Counts and yes-or-no answers are not continuous numbers. A straight line expects fewer fruits than
none and an even scatter, and gets both wrong. Generalised mixed models join two ideas: a distribution that suits the
data, and random effects for rows that belong together.

**The goal.** Fit a mixed model for counts, notice when its distribution is too narrow, and choose a better one.

## What you will learn

- How to fit counts with Poisson and negative binomial mixed models.
- What overdispersion does to a p-value.
- How to compare a model with the data, count by count.

## Data

The fruits of 625 plants of *Arabidopsis*, of 24 genotypes and 9 populations, which come with the R package lme4.
Half were clipped, as if an animal had eaten from them, and half got more nutrients. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: What is wrong with a straight line?

Many plants have no fruit, most have few, and some have more than a hundred. The linear model of lesson 5 expects
between -9 and 64 fruits. The variance between genotypes comes out as zero, and the fit is singular.

## Step: How does a model count?

The **Poisson** distribution describes counts. The model works with the logarithm of the expected count, which can never
be negative, and its coefficients multiply. With 8 in place of 1 unit of nutrients, a plant has 3.3 times as many
fruits.

In BioLang and R this is `glmer`, with the same formula as before. Every p-value here is tiny, and that should raise
suspicion.

## Step: Do the plants differ more than chance allows?

In a Poisson distribution the variance equals the mean. Here the plants scatter 38 times as much. This is called
**overdispersion**. The model believes that its counts are far more precise than they are, so its errors are too small.

The course measures this in another way, with a ratio from simulated residuals, and gets 4.7. Both say the same: the
model is much too sure.

## Step: What if the counts may scatter more?

The **negative binomial** distribution has one more number, the size, which lets the variance grow beyond the mean. The
model finds it together with everything else: 0.536, which means a lot of extra scatter.

The AIC falls from 20,985 to 5,051, a huge improvement. The effects are similar, but the errors grew. For the clipping
the error is 0.114 in place of 0.015, and p is 0.015 instead of one in a hundred billion billion. That is the honest answer: probably an
effect, not a certain one.

## Step: How many plants without fruit does each model expect?

126 plants have none. The Poisson model expects 3 of them, the negative binomial 95.

The picture sets the models beside the data. The Poisson curve has its hump where there is no hump. The negative
binomial follows the bars, except for the lowest one.

A few plants too many are empty, then. Models that add a separate chance for "no fruit at all" are called zero-inflated.
The course fits two of them with the package glmmTMB. BioLang does not have them yet, so that part is left out.

## Step: Why are our errors larger than the course's?

The first seven rows of the table belong to the negative binomial. lme4's function for it prints approximate errors, which
leave out how the groups and the fixed effects depend on each other. BioLang takes them from the curvature of the
likelihood: 0.209 in place of 0.205 for the intercept. The p-value of the clipping changes from 0.012 to 0.015.

Be careful when you check this with lme4. If it is given the size, it uses the curvature, too, but measures it with
small steps, and the result depends on a setting. We tried five: three gave 0.209, the others 0.049 and 0.157. So we
worked the curvature out a third time, separately from both programs. It gave 0.2093, 0.01646 and 0.1143, the same as
BioLang. The R program here uses a setting that agrees with that.

The Poisson rows differ in the fifth digit only, because lme4 stops its inner calculation a little earlier.

## Step: Are these the numbers of the course?

The table compares the remaining numbers with ours. The Python program shows the counts and the straight line only:
statsmodels has no mixed model for counts that is fitted by maximum likelihood.

## Exercises

1. How many times more fruits do unclipped plants have, and between which two values does that lie?
2. Ask only whether a plant has any fruit. By how much do nutrients multiply the odds?
3. Would the clipping be judged differently with the Poisson model?

## Common mistakes

- **Trusting a Poisson model without looking at the scatter.** Real counts nearly always scatter more.
- **Reading a coefficient as a number of fruits.** It is a logarithm: take the exponential, and multiply.
- **Taking logarithms of the counts instead.** Zeros have none, and the scatter stays uneven.
