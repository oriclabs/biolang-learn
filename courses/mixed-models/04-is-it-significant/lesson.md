# Is it significant?

**The question.** Does too little sleep slow people down, or could these numbers be chance?

**Why it matters.** lme4 prints no p-values, on purpose. A p-value needs degrees of freedom, and with rows that belong
together nobody can say exactly how many there are. There are four ways around that, and they do not always agree.

**The goal.** Know the four ways, use them, and know which one to trust when they differ.

## What you will learn

- How to compare two models with a likelihood ratio test.
- What the degrees of freedom of Satterthwaite are.
- How a bootstrap makes its own yardstick, written in forty lines.

## Data

The sleep study of lesson 2 and the dragons of lesson 3. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: Is the model better than none?

The **likelihood** says how probable the data is under a model. A larger model always fits a little better. The
likelihood ratio test asks whether it fits better than the additional numbers alone explain: twice the difference of the
log-likelihoods is compared with a chi-square distribution.

Against a model that knows only the average, the sleep model improves by 209 for 4 more numbers. That is no chance.

For such comparisons the models are fitted by **maximum likelihood**, with `{reml: false}`. The usual criterion, REML,
cannot be compared between models with different fixed effects.

## Step: Is the slope real? A likelihood ratio test

To test one effect, leave it out and compare. Without `Days` the fit is worse by 23.5, for one number: p = 0.0000012.

## Step: What do estimated degrees of freedom say?

Satterthwaite's method estimates how many degrees of freedom an effect has. For the slope these are 17: 18 people, less
one. Not 180 rows. The F-test gives p = 0.0000033.

R's packages offer the method of Kenward and Roger as well, which BioLang does not have. For this balanced data the
course prints the same numbers for both.

## Step: May a t be read as a z?

With very many groups, t is nearly normal, and one can do without degrees of freedom. With 18 people it is not: the
p-value comes out as 1.3e-11 in place of 3.3e-6. It is the least careful of the four.

The normal curve has two tails, and both count. Take the tail beyond the size of z, without its sign, and double it. The
course's answer for the interaction uses the negative value and gets 1.75, which cannot be a probability.

## Step: What does chance alone do? The bootstrap

The three methods above borrow a distribution from theory. A **parametric bootstrap** makes its own:

1. Fit the smaller model, the one in which the effect does not exist.
2. Let it make new measurements, a thousand times.
3. Fit both models to each and note the difference.
4. Count how often chance alone does as well as the real data did.

Not one of the thousand reached 23.5, so p is about 1 in 1,001. With more rounds it could become smaller.

The program does this in the open: `share` and `bootstrap` at its top are ordinary functions. The whole
lesson fits about 14,000 models in half a minute or so.

## Step: Do people differ in their slopes?

The likelihood ratio test can be asked this, too, and says p = 7e-10. But for a random effect its theory does not hold.
A variance cannot be less than zero, so "no difference" lies on the edge of what is possible. The p-value comes out too
large. Here the bootstrap is the better judge, and it agrees.

Whether to test this at all is another question. If the design says that people were measured repeatedly, the random
effect belongs in the model whatever its p-value.

## Step: Which effects do the dragons need?

Leave out one effect at a time. The interaction is not needed (p = 0.24). Then, from the model without it, neither the
scales (p = 1e-7) nor the wingspan (p = 0.004) can go.

The F-tests agree. Note the wingspan: 4 degrees of freedom, since there are only five ranges, though 200 dragons.

For the F-test of the wingspan the scales are written as -1/2 and 1/2. Its coefficient is then the average slope over
both kinds of dragons, which is what R's table tests. With "chromatic" as the reference it would be the slope of the
chromatic ones only.

The picture shows the model that remains: two parallel lines in each range.

## Step: Does the bootstrap agree?

The last column holds what the course prints. The numbers of a bootstrap differ from run to run, so they are not
expected to be equal, and they are not compared. The conclusions are the same in all seven cases.

The bootstrap is more careful about the wingspan than the likelihood ratio test: 0.01 against 0.004. With five ranges
the theory of large numbers is a stretch.

R does the same here with 100 rounds, to save time, and the Python program leaves the bootstrap out.

## Step: Why do some digits differ from the course?

Lesson 3 explained it: with its usual settings lme4 stops a little before the best fit of the dragon model. The F-tests
use that fit. The largest difference is 0.3 percent.

## Step: Are these the numbers of the course?

The table compares the remaining numbers with ours.

## Exercises

1. Take the eight irrigated fields. Is their whole model better than the average alone?
2. Does the way of irrigation change the difference between the varieties?
3. And do irrigation and variety themselves matter?

## Common mistakes

- **Comparing REML fits that differ in their fixed effects.** Fit both with `{reml: false}`.
- **Trusting a likelihood ratio test for a random effect.** Its p-value comes out too large.
- **Dropping a random effect because it is not significant.** The design put it there.
