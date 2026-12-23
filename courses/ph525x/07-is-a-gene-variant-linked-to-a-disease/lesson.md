# Is a gene variant linked to a disease?

**The question.** Of 50 people with the genotype aa, 10 have a disease. Of 200 others, 20 have it. Is that 20% against 10% more than chance?

**Why it matters.** Many results in biology are counts, not measurements: ill or healthy, mutated or not, alive or dead. The studies that link gene
variants to diseases run such a test a million times.

**The goal.** Follow the chapter on association tests: Fisher's exact test, the chi-square test, and the odds ratio with its interval.

## What you will learn

- How to test counts in a two by two table.
- What an odds ratio is.
- Why a small p-value can go with a small risk.
- How to put an interval around an odds ratio.

The biostatistics lessons on categorical data treat these tests at more length.

## Data

There is no file. The program makes the table of 250 people, with the numbers of the course.

## Step: Taste the tea.

Muriel Bristol said she could taste whether milk or tea was poured first. Ronald Fisher tested her with eight cups, four of each kind. Say she
picks 3 of the 4 right. Can she really taste it?

Suppose she only guesses. Then she picks 4 of 8 cups at random. There are 70 ways to do so, and 16 of them give 3 right, 1 gives all 4. The p-value is 17 / 70 = 0.243.

This is **Fisher's exact test**. Three of four does not convince. Even four of four gives only 1 / 70 = 0.014.

## Step: Count people in a table.

Now the 250 people:

| Genotype | Healthy | Ill |
|---|---|---|
| AA or Aa | 180 | 20 |
| aa | 40 | 10 |

A t-test compares means of measurements. Here each person is only a 0 or a 1, so count them instead.

## Step: Compare the odds.

The **odds** are the ill divided by the healthy: 10 / 40 = 0.25 for aa, 20 / 180 = 0.11 for the others. Their ratio is the **odds ratio**: 2.25. With no link it
would be 1.

Odds are not the risk. The risk is 20% against 10%, twice as high.

## Step: Compare with what chance expects.

In all, 30 of 250 people are ill, or 12%. Without a link you expect 12% in both groups: 24 of the 200 and 6 of the 50. You saw 20 and 10.

The **chi-square test** adds up how far the counts are from the expected ones. Here p = 0.089, so chance is a possible explanation.

For small tables the test makes the difference a little smaller first, a correction by Yates. Without it p = 0.052. Fisher's exact test gives 0.085. Choose the test
before you see the results.

## Step: Take ten times as many people.

Keep all shares the same and only add people:

| People | Odds ratio | p-value |
|---|---|---|
| 250 | 2.25 | 0.089 |
| 500 | 2.25 | 0.0099 |
| 1,250 | 2.25 | 0.000022 |
| 2,500 | 2.25 | 0.0000000012 |

The risk is the same in every row. Only the certainty grows. Large genetic studies report tiny p-values for odds ratios barely above 1: a real link that hardly
matters for one person.

## Step: Give the odds ratio an interval.

An odds ratio is a ratio of ratios, and its spread has no simple formula. Its logarithm is better behaved. **Logistic regression** estimates it: 0.811, with a standard error of 0.425.

Go two standard errors to each side and undo the logarithm. The odds ratio is 2.25, with an interval of 0.96 to 5.26. It includes 1, which agrees with the p-value above 0.05.

The interval is not symmetric: it reaches further up than down. That is right for a ratio.

This test's own p-value is 0.056, not 0.089. It uses another approximation.

## Common mistakes

- **Reading an odds ratio as a ratio of risks.** They are close only when the disease is rare.
- **Judging a link by its p-value alone.** Look at the odds ratio and its interval.
- **Taking a link for a cause.** The two groups may differ in other ways, such as ancestry.
- **Using the chi-square test for tiny counts.** If you expect fewer than about 5 in a cell, use Fisher's exact test.

## Your own data

Count the four cells. `fisher_exact(a, b, c, d)` suits small numbers, `chi_square_contingency([[a, b], [c, d]])` larger ones and larger tables. To allow for age or
sex, use `glm` with the family `binomial`.

## Exercises

1. In a second study, 12 of 60 people with aa are ill and 30 of 340 others. What are the odds ratio and Fisher's p-value?
2. How often would someone who guesses pick at least 5 of 6 right, with twelve cups, six of each kind?
