# Can you trust the model? Influence and collinearity

**The question.** The model is fitted and the p-values are small. What could still be wrong?

**Why it matters.** Software fits a model to anything. It does not tell you that one row decided the result, that two predictors say the same thing, or that
your trays share a greenhouse.

**The goal.** Check a generalised linear model: the kind of outcome, independence, influence and collinearity.

## What you will learn

- Which assumptions stay and which ones go, compared with a linear model.
- How to find influential rows.
- What a variance inflation factor is.
- How to notice that the data scatter too much.

## Data

The diabetes tests, the rats' levers, and 48 trays of 25 seeds under two light conditions and three watering frequencies.

## Step: What must hold for a generalised linear model?

- **The right distribution.** Yes or no is binomial. So are successes out of a known number of trials.
- **The right link.** For the binomial family the logit is the usual choice.
- **Independence.** One row must not tell about another. Only the design of the study can answer this.
- **No single row decides.**
- **The predictors do not repeat each other.**

Normal residuals and equal variances are not on the list.

## Step: Does anybody pull the model over?

Cook's distance says how much all coefficients move when a row is left out. Nobody here comes near 0.5, the usual line for a second look.

## Step: Do the predictors say the same thing?

The variance inflation factor says how much larger the variance of a coefficient is because of the other terms. 1 is none, and above 5 or 10 is
a reason to look.

With the interaction in the model you get 38, 24 and 69. That is no fault: a product of glucose and blood pressure is always tied to
both. Judge the predictors in the model without it: 1.02 for each. They are nearly independent.

## Step: Are the rats' levers sound?

Yes. No row above 0.14, and no factor above 3. But if two rats of the same litter took part, or the same rat came twice, only the notes
of the study would tell.

## Step: Can the seeds be modelled?

The course leaves this open. Here is our answer: not like this.

- The trays stand in four greenhouses, and those differ. The greenhouse belongs in the model.
- Even then the deviance is 129 for 39 degrees of freedom. With 25 seeds per tray this test means something: trays differ far more than chance
  allows. This is **overdispersion**, and the last lesson is about it.
- One tray has a Cook's distance of 1.5.

The model reports a clear interaction between sun and medium watering. With errors that respect the scatter little is left of it, as exercise 2 shows.

## Step: Are these the numbers of the course?

9 numbers that the course prints, beside ours. All agree. For the levers the course's R package also lists the square root of each. Python's usual
function gives slightly different values, because it looks at the predictors alone and not at the fitted model.

## Common mistakes

- **Throwing out a row because it is influential.** Look at it first. Take it out only if it is wrong.
- **Removing an interaction because of its inflation factor.**
- **Skipping the question of independence** because no number answers it.
