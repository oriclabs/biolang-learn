# Does the model fit well enough? Deviance, AIC and pseudo R squared

**The question.** Your model is better than none. Is it good? And could a simpler one do as well?

**Why it matters.** A tiny p-value says that the predictors matter. It does not say that the model describes the data, nor that every term
earns its place.

**The goal.** Judge a model by its deviance and its AIC, take terms out one at a time, and know what each number can and cannot tell.

## What you will learn

- When the residual deviance tests the fit, and when it does not.
- What the AIC rewards and punishes.
- How to simplify a model step by step.
- What a pseudo R squared is.

## Data

The diabetes tests of 728 people and the 54 roses with aphids.

## Step: Is the deviance small enough?

If a model fits, its residual deviance is close to its degrees of freedom. Here it is 748 for 724, and the chi-square test gives p = 0.26. The course reads that as
a good fit.

Be careful. The test holds for proportions out of many trials and for large counts. With one yes or no per row the deviance has
hardly any connection to the fit. Exercise 1 shows it: for a rare outcome, a model that knows nothing gets a perfect p-value. For yes/no data, look
at the predictions instead.

## Step: What does the AIC say?

AIC = 2 x number of coefficients - 2 x log likelihood. A lower one is better. Each coefficient costs 2, so a term must earn its
place. The number has no meaning alone, 756 is neither good nor bad. It only compares models of the same data.

## Step: Which terms may go?

Start with the full model and take out the term whose loss lowers the AIC most. Stop when every loss raises it.

- Without the interaction: 754.64, lower than 756.01. It goes.
- Then without the blood pressure: 756.20. Higher, so it stays.
- Without glucose: 919.52. It surely stays.

Blood pressure stays by a small margin. The AIC is more generous than a test at 0.05.

## Step: How much does it explain?

A logistic model has no R squared. McFadden's stand-in is 1 - residual deviance / null deviance, here 0.20. Values are much lower than those of a
linear model, so do not compare the two.

## Step: How well do buds and cultivar tell where aphids sit?

The course's exercise. Both terms stay: 66.67 with both, 67.51 without the buds, 75.19 without the cultivar. The buds stay though their
p-value was 0.10.

## Step: Are these the numbers of the course?

15 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Testing the fit of yes/no data by the deviance.**
- **Comparing the AIC of models with different rows or a different outcome.**
- **Believing the p-values of a model that was chosen step by step.** The same data chose the terms and then judged them, so the p-values
  are too small.
