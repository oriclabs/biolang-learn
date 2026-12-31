# Several predictors in one Cox model

**The question.** Patients with surgery stay longer, and so do older ones. Is that one effect or two?

**Why it matters.** Older patients may have surgery more often. Two separate models would then count the same thing twice.
A model with both predictors asks what each one adds when the other is held still.

**The goal.** Build a Cox model with several predictors, test an interaction, and check the result.

## What you will learn

- How coefficients change when other predictors join.
- How to test whether an interaction is needed.
- How to use predictors with names instead of numbers.

## Data

The stays of 210 patients in hospital, the visits of 89 people to a shop on the web, and 29 penguin eggs with the day on
which they hatched.

## Step: What do three predictors say together?

Add the names to the formula with `+`. The hazard ratio of age stays at 0.95. That of surgery is 0.64, where it was 0.60
alone, so nearly all of its effect is its own and not that of age.

For a weekend admission the ratio is 0.79 with p = 0.14. There is no clear evidence of an effect.

The concordance rises only from 0.68 to 0.70. Age does most of the work.

## Step: Does the effect of age depend on surgery?

`age * surgery` in the formula stands for both predictors and their **interaction**. The interaction gets p = 0.53. The
likelihood ratio test of the two models agrees: chi-square 0.39 on 1 degree of freedom.

Look at what happened to surgery. Its p-value went from 0.003 to 0.94. Surgery has not lost its effect. In a model with an
interaction this row describes patients of age 0, and there are none. The next lesson comes back to it.

## Step: Are the hazards proportional?

`cox_zph` gives a row for each term and one for the whole model. The smallest p-value is 0.25, so nothing speaks against
the model. The curve through the residuals of the weekend climbs after day 30, but only a few patients are left there.
The two log-log curves run side by side until they meet at the very end.

For a predictor that is 0 or 1 the residuals form two bands. That is normal.

## Step: Does a discount make people buy sooner?

This is the first of the course's exercises. The event is a purchase, and the predictors are words. The first word in the
alphabet is the reference: desktop, and the discount called `discount`.

No term is below p = 0.05, and the whole model has p = 0.11. The interaction comes closest, with 0.46 times the hazard
and p = 0.10. The hint is that a missing discount matters on mobiles, but 73 purchases are too few to be sure.

## Step: When do the penguins hatch?

The course's last exercise leaves the answer open, so here is ours. Only the experience of the parents matters: eggs of
first-time parents have 0.16 times the hazard of hatching, with p = 0.0008. They hatch much later.

Temperature and mass show nothing. With 23 hatched eggs and three predictors, only a strong effect can be seen. The
hazards are proportional as far as the test can tell, with p = 0.59 for the whole.

The curves in the two figures bend up and down. With 29 eggs such bends come from a handful of points, so do not read a
shape into them.

## Step: Are these the numbers of the course?

70 numbers that the course prints, beside ours. All agree.

## Exercises

1. Add the type of hospital to the three predictors. Does the model get better?
2. Does the order of the predictors in the formula matter?
3. Is the effect of a weekend admission visible among patients without surgery?

## Common mistakes

- **Reading a main effect on its own when its interaction is in the model.** It holds only where the other predictor is 0.
- **Too many predictors.** A common rule of thumb asks for ten events or more for each coefficient.
- **Dropping a predictor for its p-value alone.** If you planned to adjust for it, keep it.
