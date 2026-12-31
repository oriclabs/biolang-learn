# When counts scatter too much: negative binomial regression

**The question.** Fish from three lakes carry parasites. Does the number depend on the lake and on the length of the fish, when fish of the same length differ
so much?

**Why it matters.** Most counts in biology scatter more than the Poisson distribution allows. A Poisson model then calls chance a discovery. The
negative binomial model has one more number for the extra scatter. DESeq2 and edgeR use it for RNA-seq.

**The goal.** Recognise overdispersion, fit a negative binomial model, test its terms, and see when changing a predictor helps more than changing the
distribution.

## What you will learn

- What theta means.
- How errors and p-values change when the scatter is taken seriously.
- How to test a term of a negative binomial model.
- When to take the logarithm of a predictor.

## Data

Parasites in 64 fish, colonies in 90 dishes of bacteria with three treatments, and plant species on the 30 Galapagos islands.

## Step: How many parasites does a fish have?

Longer fish have more, and the points spread out as the numbers grow.

## Step: Does a Poisson model do?

No. The deviance is 1056 where about 58 is expected, and the scatter is 18 times too large.

## Step: What does the negative binomial model change?

The variance is now mean + mean x mean / theta. A small theta means much extra scatter, and with a very large one you are back at Poisson.

Here theta is 3.4. The scatter falls to 1.08 and the AIC from 1429 to 616. The two curves look nearly the same. What changes are the errors: that of
the length is four times larger. In the table of the Poisson model lake B differed from lake A (p = 0.005). Now it does not (p = 0.47).

## Step: Which terms does it need?

The interaction adds nothing (p = 0.93). For this test compare the likelihoods of the two models, because each has its own theta.

The table tests term after term at the theta of the full model. Lake and length both matter.

## Step: Does the treatment stop the bacteria?

The course's exercise. The high dose does: the colonies fall to 31 percent. The low dose does not clearly do anything (p = 0.09). Older dishes have more
colonies.

## Step: Why does no model fit the Galapagos plants?

The number of species against the number of endemic ones, four times:

- **A and B.** Both curves shoot up at the right end. The log link makes them exponential, and the points are not. Another distribution does not help.
- **C and D.** Take the logarithm of the endemics. Now the model is a power law, and it fits. The AIC falls from 274 to 214.

One island has no endemic species, and 0 has no logarithm. We left it out and say so. Exercise 3 shows what adding 1 would do.

The course gives no Python code here because its method did not converge. Ours searches for the best theta first, and then it works.

## Step: Are these the numbers of the course?

36 of the 37 numbers agree. The intercept of the additive model is 1.78005 here and 1.78006 in the course, where R's `step()` stopped searching a little early.
When R fits this model by itself it gives 1.78005 too.

## Common mistakes

- **Trying Poisson only.** Always look at the dispersion.
- **Changing the distribution when the shape is wrong.** Look at the curve first.
- **Comparing the AIC of a model for y with one for log(y).** The scales differ, so the numbers do not compare. Panel C has no place in that contest.
