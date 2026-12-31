# How many samples are enough?

**The question.** You plan an experiment. How many animals, patients or plots do you need?

**Why it matters.** With too few, you will probably miss an effect that is really there. With too many, you waste money, time
and animals. You can work it out before you start.

**The goal.** Plan t-tests, ANOVAs and linear models: from the size of the effect to the number of samples, and back.

## What you will learn

- What power, significance level and effect size are, and that any three of four numbers give the fourth.
- How to plan a t-test with Cohen's d.
- How to plan a linear model with Cohen's f².
- How to turn a pilot study into a plan.

## Data

The small tables of the earlier lessons serve as pilot studies: fish, cortisol and lobsters. New are the shells of
mussels from five places, and seizures of patients of different ages.

## Step: How many people for a medium effect?

Four numbers belong together:

- **Effect size d:** the difference between the means, in standard deviations. 0.2 is small, 0.5 medium, 0.8 large.
- **Significance level:** how often you accept a false alarm, usually 0.05.
- **Power:** how often you find an effect of that size if it exists, usually 0.8.
- **n:** the number in each group.

For d = 0.5 you need 63.77, so 64 in **each** group. Always round up.

## Step: Which effect can 30 people in each group show?

Turn the question round when n is fixed by the budget. Thirty in each group find a difference of 0.74 standard deviations with
a power of 80%. Anything smaller will often be missed.

## Step: How does power grow?

One curve for each effect size. For a large effect 26 are enough. For a small one even 100 give
less than 30%.

## Step: How many fish would have been enough?

The fish of two rivers from lesson 2 are d = 0.94 apart. Nineteen from each river would find such a difference with 80%
power.

## Step: And for three groups or a line?

For linear models the effect size is f² = R² / (1 - R²). The model of the lobsters has R² = 0.18, so f² = 0.219.

The calculation needs two degrees of freedom. `u` is the number of parameters without the intercept, here 2 for three foods. The answer
`v` is what is left for the residuals, 44.12. The number of animals is n = u + v + 1, with v rounded up: 48. The study had 18.

## Step: One sample, and pairs

A stricter level and more power cost animals: 21 fish become 38. Pairs are cheap. The cortisol of 13 patients, each measured
twice, is enough even at a level of 0.01.

## Step: Mussels, seizures and a new drug

The course's exercises. The mussels' places differ a lot (f² = 0.84), and 20 shells are enough. The age explains 0.09% of
the seizures, so it would take 11,496 patients to show that it does anything. Ask whether an effect that small matters at all.

For a drug with interactions, count the parameters: drug, sex, age and their three pairwise interactions make u = 6. With f² = 0.15
you need v = 116, so 123 patients.

## Step: Are these the numbers of the course?

19 numbers that the course prints, beside ours. All agree in the digits that hold. R's package pwr stops its search a little early, so
its last printed digits can be off: 44.12292 where the exact answer is 44.12289.

## Common mistakes

- **Taking the effect from a small pilot as the truth.** Small studies that found something tend to overstate it. Plan for the
  smallest effect that would matter to you.
- **Computing the power after the study from its own result.** That is only the p-value in other clothes.
- **Counting the same animal twice.** Ten measurements of one mouse are not ten mice.
