# From a question to a model

**The question.** Are dragons with longer wings more intelligent, and does the colour of their scales matter?

**Why it matters.** With several columns there are many possible models. Which effects are fixed, which are random, and
which lines may differ between groups follows from the design and from the question. The computer cannot decide that.

**The goal.** Go from a description of an experiment to a formula, and notice when a model asks too much of the data.

## What you will learn

- How to find the random effects of an experiment.
- What it means that a fit is singular.
- Why two programs can print slightly different numbers for the same model.

## Data

Two varieties on eight watered fields, 200 dragons of five mountain ranges, and how well three solutes dissolve. All
three data sets are made up by the course. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: Which fields and varieties were there?

Lesson 1 fitted this model. The picture sets what it expects for each half field (circles) beside what was harvested
(triangles). They lie close together, since each field has a level of its own.

## Step: Do dragons with long wings know more?

Taken together, intelligence rises with the wingspan. But the dragons come from five ranges, and the second picture
shows that these differ. Dragons of one range may resemble each other, by descent or by food.

## Step: Which effects are fixed, and which are random?

We ask about the wingspan and the scales, and whether one changes the effect of the other. These are the fixed effects:
`wingspan * scales`. The ranges are where the dragons come from, and stand for all ranges: the random effect.

The wingspan varies within each range, so its effect may differ from range to range. That gives
`(1 + wingspan | mountain)`.

In general, one unit more of wingspan goes along with 1.00 points more. Metallic dragons score 15.6 points higher.

## Step: What do its lines look like?

Within a range the two lines have nearly the same slope, because the interaction is one number for all ranges. Between
ranges the slopes differ. In range D they are steepest.

## Step: May everything be random?

`(1 + wingspan * scales | mountain)` lets every fixed effect differ between ranges. That takes four variances and six
correlations, from only five ranges. The program warns that the fit is **singular**: a correlation has gone to -1,
which means that the data cannot tell these effects apart.

Such a model is not wrong as a wish. It is only more than five ranges can answer. The simpler model is the one to use,
and seven more numbers improve the criterion by just 4.8.

## Step: What if the group is only there to be counted?

Three solutes were dissolved in several solvents. A technician wants to know which solute dissolves best. The solvents
are not the question, but they must be accounted for: `dissolve ~ solute + (1 | solvent)`. Solute B dissolves best, 4.3
above A, and the solvents differ little.

## Step: Why do some digits differ from the course?

A mixed model has no formula for its result. The program searches for the values that make the criterion as small as
possible, and stops when it no longer gets better. With lme4's usual settings, which the course uses, the search for the
dragon model stops at 1628.281263. The best value is 1628.281259. BioLang finds it, R finds it with another optimizer,
and Python finds it as well.

That is a difference in the ninth digit, and it moves the variance between ranges from 8.83 to 8.88. The first table of
this step shows all such numbers. For the dragon model the largest difference is 0.6 percent, for the singular model
3.7 percent. None of it changes a conclusion. It does show how many digits of a variance deserve trust.

## Step: Are these the numbers of the course?

The remaining numbers agree to the last printed digit.

The Python program leaves out the model with everything random, for which statsmodels does not reach the best fit.

It also computes the errors by the usual formula, as lme4 and BioLang do. The errors that statsmodels itself prints allow
for the uncertainty of the variances in another way: 3.70 in place of 3.68 for the intercept.

## Exercises

1. Leave the scales out of the model. How much smarter is a dragon with 10 more units of wingspan?
2. In which mountain range do long wings go along with the most intelligence?
3. Let the effect of the scales differ between ranges, too, but not the interaction. How many variances and
   correlations does the model have?

## Common mistakes

- **Making everything random that can be.** The data must have enough groups for it.
- **Ignoring the word singular.** It says that the model is larger than the data.
- **Trusting the last digits of a variance.** They depend on where a search stopped.
