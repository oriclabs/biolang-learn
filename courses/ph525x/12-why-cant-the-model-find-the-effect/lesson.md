# Why can't the model find the effect?

**The question.** You gave two treatments to female mice and two to male mice. Now you want to know the effect of sex. Why does the model refuse?

**Why it matters.** This mistake is made before any data exist, and no statistics can repair it. It happens often: all controls in one batch, all patients in another. A minute of checking the design saves the experiment.

**The goal.** Follow the chapter on collinearity. See why some questions have no answer, and how to check a design.

## What you will learn

- What it means that columns of a design are collinear.
- What the rank of a matrix tells you.
- How a balanced design solves the problem.

## Data

There is no file. The matrices are written in the program.

## Step: Find two answers to one question.

Solve this for a, b and c:

- a + c = 1
- b − c = 1
- a + b = 2

One answer is 1, 1, 0. Another is 0, 2, 1. There is no end of them. The third equation is just the sum of the first two, so it tells you nothing new. You have two facts and three unknowns.

The **rank** of a matrix counts the columns that are not made up of others. Here it is 2, with 3 columns.

## Step: See a design where sex and treatment are mixed up.

Eight mice, four treatments. A and B went to females and C and D to males:

| Mice | Sex | A | B | C | D |
|---|---|---|---|---|---|
| 1, 2 | 0 | 1 | 0 | 0 | 0 |
| 3, 4 | 0 | 0 | 1 | 0 | 0 |
| 5, 6 | 1 | 0 | 0 | 1 | 0 |
| 7, 8 | 1 | 0 | 0 | 0 | 1 |

The column for sex is the sum of C and D. Columns like these are called **collinear**. The design has 5 columns, but rank 4.

In words: every male got C or D. If the males weigh more, is it because of sex or because of treatment? Nobody can tell. The two are **confounded**.

## Step: Mix the sexes within each treatment.

Give each treatment to one female and one male. The rank is now 5, as many as there are columns. Every effect can be estimated, with the same eight mice.

## Step: Watch the model fail, and work.

This step is ours. We make up weights where sex adds 2 and the treatments give 10, 11, 12 and 13, plus a little chance.

With the mixed-up design, BioLang stops with an error: "singular matrix — collinear predictors". That is the best thing that can happen. Other programs carry on:

| Program | What it does |
|---|---|
| BioLang | stops with an error |
| R | leaves out D, and gives sex an effect of 15.3 |
| NumPy | picks one answer of many, with sex at 9.7 |

The truth is 2. The balanced design finds 2.30, and 9.75, 11.05, 11.75 and 13.15 for the treatments.

## Step: Two answers that fit equally well.

Go back to the mixed-up design. Say that sex has no effect, or an effect of 2, or of 100. If C and D shrink by the same amount, the model fits the data exactly as well each time. The sum of squared errors is always 1.

So the data can't tell you which is true. More mice in the same design would not help either.

## Common mistakes

- **Running the experiment first and thinking about the design later.**
- **Trusting a coefficient because the program printed one.** Look for `NA` in R, and check the rank.
- **Leaving out the confounder.** The model then runs, but the effect of C still contains the effect of sex.
- **Hoping that more samples help.** Only a different design does.

## Your own data

Make a table with one row for each planned sample, then compare
`rank(design)` with `ncol(design)`, where the design is `model_matrix(t, "~ batch + group")`. If the rank is smaller, change the plan now.

## Exercises

1. A study has 12 samples in three batches. Batch 1 holds only controls, batches 2 and 3 only patients. What is the rank of the design `~ batch + group`, and how many columns does it have?
2. You swap one control of batch 1 with one patient of batch 2. What is the rank now?
