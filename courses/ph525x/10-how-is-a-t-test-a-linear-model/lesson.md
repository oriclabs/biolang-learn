# How is a t-test a linear model?

**The question.** Do mice on a high-fat diet weigh more? You have answered it with a t-test. Can a linear model answer it too?

**Why it matters.** A t-test compares two groups and stops there. A linear model gives the same answer for two groups, and then goes on: more groups, two factors, batches, age. Most tools for gene expression fit one model like this for each gene.

**The goal.** Follow the chapter on linear models in practice with the 24 mice of the first lesson.

## What you will learn

- How a design matrix turns groups into numbers.
- What the coefficients of such a model mean.
- How they are calculated.
- Which t-test is the same as a linear model.

## Data

| File | What it holds |
|---|---|
| `femaleMiceWeights.csv` | Diet and weight of 24 female mice, 12 on each diet |

## Step: Look at the two diets.

Each square is a mouse. The mice on the high-fat diet (`hf`) are heavier on average, 26.83 g against 23.81 g, but the two groups overlap.

The squares are moved sideways a little so that they don't hide each other. Only the height means something.

## Step: Turn the diet into numbers.

A model needs numbers, and "chow" is a word. The **design matrix** translates it. Each mouse gets one row with two columns:

| Mouse | (Intercept) | Diethf |
|---|---|---|
| on chow | 1 | 0 |
| on high fat | 1 | 1 |

There is no column for chow. It is the **reference**, the group that the other is compared with. R and BioLang take the first name in the alphabet, unless you choose another.

## Step: Solve for the coefficients.

The model says: weight = first coefficient × 1 + second coefficient × (0 or 1) + chance. Which two coefficients fit best? Those with the smallest sum of squared errors, called **least squares**.

A formula gives them directly: (XᵀX)⁻¹XᵀY. X is the design matrix and Y the list of weights. The result is 23.8133 and 3.0208.

These are familiar numbers. The first is the mean of the chow mice. The second is the difference of the two means.

## Step: Let lm do the work.

Nobody types that formula every time. `lm("Bodyweight ~ Diet", mice)` builds the design matrix, solves it and adds standard errors and p-values.

| Term | Estimate | Standard error | t | p |
|---|---|---|---|---|
| (Intercept) | 23.81 | 1.04 | 22.9 | 8 × 10⁻¹⁷ |
| Diethf | 3.02 | 1.47 | 2.06 | 0.052 |

The tiny p-value in the first row only says that mice weigh more than 0 g. Look at the second row. The diet explains 16% of the variance in weight.

## Step: See the coefficients as arrows.

The green arrow is the intercept. It goes from 0 up to the mean of the chow mice. The orange arrow starts there and goes up to the mean of the high-fat mice.

This picture helps a lot in the next lesson, where there are eight arrows.

## Step: Compare with the t-test.

The t of the model and the t of the t-test are the same number: 2.055174. This is no accident. Both ask the same question with the same assumption.

The assumption is that the spread is equal in both groups. So the twin of the linear model is the t-test **with equal variances**. Welch's t-test, the default in R and BioLang, does not assume it and gives p = 0.053 instead of 0.052.

## Common mistakes

- **Reading the coefficient `Diethf` as the mean of the group.** It is the difference from the reference.
- **Not checking which group is the reference.** With the other one, the sign turns around.
- **Reading meaning into the p-value of the intercept.**
- **Using a linear model when the groups spread very differently.** It assumes that they don't.

## Your own data

Write your formula as "result ~ group". Name your control as the reference, as in
`lm("weight ~ group", t, {reference: {group: "control"}})`. `model_matrix(t, "~ group")` shows the design.

## Exercises

1. What are the two coefficients if high fat is the reference?
2. Leave out the intercept with `"Bodyweight ~ 0 + Diet"`. What do the two coefficients mean now?
