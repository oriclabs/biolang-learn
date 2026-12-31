# May you believe the model? Checking a Cox model

**The question.** The model says that age lengthens the stay. Is it a good model, and does the data obey its rules?

**Why it matters.** A Cox model always gives hazard ratios, also when they mean nothing. It assumes that each effect is a
straight line on the scale of the logarithm, and that it is the same on day 1 and on day 40. Both can be looked at.

**The goal.** Check a Cox model with three pictures and two numbers.

## What you will learn

- What the concordance counts.
- How martingale residuals show the shape of an effect.
- How log-log curves and Schoenfeld residuals show whether an effect lasts.

## Data

The stays of 210 patients in hospital, and the survival of 228 people with advanced lung cancer.

## Step: How often does the model get the order right?

Take two patients of whom we know who went home first. Did the model give that one the higher risk? Do so for every pair:
the share of right answers is the **concordance**. Two patients of the same age count one half.

The program counts it by hand for the first 40 patients. For all 210 it is 0.68. Guessing gives 0.5, and a perfect order
gives 1.

The concordance knows only the order. It does not say how far off the times are.

## Step: Is the effect of age a straight line?

A **martingale residual** is the events seen for a patient, 1 or 0, less the events that one would expect by then. Take
them from a model without any predictors and draw them against age. The curve through them has the shape that the effect
of age should have in the model.

It falls all the way, and nearly straight. So one coefficient for each year is enough. A U or a bend would ask for a
transformation of the predictor.

Only predictors that are numbers need this check.

## Step: Do the curves of the groups keep their distance?

If the hazards are proportional, the curves of log(-log(survival)) run side by side. The two curves of surgery do, apart
from the first days, where each step stands for one or two patients.

For age this does not work. Every age has a curve of its own, and nobody can read them. The figure shows only the ages
that five divides, and even those are too many.

## Step: Does the effect of age change with time?

For numbers there is something better. Whenever somebody goes home, compare the age of that patient with the age that the
model expects of the next one to go. The difference is a **Schoenfeld residual**.

If the effect is the same at all times, these residuals scatter around zero from the first day to the last. They do.

## Step: Is there a test for that?

`cox_zph` tests whether the residuals drift with time, as R's `cox.zph` does. For age p = 0.34, and for surgery p = 0.52.
There is no sign that either effect changes.

Look at the figure as well. A small data set can hide a drift from the test, and in a huge one the test finds drifts that
do not matter.

## Step: Which model of the lung cancer patients is best?

This is the course's exercise. The three models have concordances of 0.55, 0.53 and 0.56, all close to guessing. The model
with both predictors has the highest, by less than its error, and it lost 14 patients on the way.

Age alone is the better choice. It explains nearly as much, with one predictor less and all the patients.

## Step: What do its residuals say?

For age the curve rises gently, so a straight line will do. For the weight loss it goes up and comes down again, and a
single coefficient cannot follow that. This may be why the model found nothing.

The Schoenfeld residuals of both predictors stay around zero, and the test agrees: p = 0.70 for both together. The
hazards are proportional enough.

## Step: Are these the numbers of the course?

10 numbers that the course prints, beside ours. All agree.

## Exercises

1. Does the effect of a weekend admission change with time?
2. Which concordance does a model have that knows nothing? Give every patient a random number as the only predictor.

## Common mistakes

- **Trusting a small p-value without the checks.** A strong effect that changes with time is still wrong as one number.
- **Comparing the concordance of models with different patients.** Missing values make the sets differ.
- **Reading single points.** The residuals are skewed by nature, and only the trend counts.
