# When does one effect depend on another?

**The question.** A spider's leg holds on to glass when it pulls and when it pushes. Is the difference the same for all legs?

**Why it matters.** "Does the drug work differently in men and women?" "Does the mutation change the response to treatment?" These are questions about an **interaction**: one effect depends on another. They need their own term in the model, and people often test them the wrong way.

**The goal.** Follow the chapter on interactions and contrasts, from one leg pair to a full model with two factors.

## What you will learn

- How to model two factors at once.
- How to compare any two groups with a contrast.
- What an interaction term means.
- How to read an analysis of variance table.

## Data

| File | What it holds |
|---|---|
| `spider_wolff_gorb_2013.csv` | 282 measurements of friction, by leg pair (L1 to L4) and movement (pull or push) |

Jonas Wolff and Stanislav Gorb measured how well the hunting spider *Cupiennius salei* sticks to glass (Scientific Reports, 2013).

## Step: Look at the friction of each leg.

Two things stand out. Pulling (light boxes) gives more friction than pushing (dark boxes). And the pull grows from the first leg pair to the last, from 0.92 to 1.40.

The boxes also differ in height, so the groups don't spread equally. The models here assume that they do. The course sets this aside to keep the example simple. In your own work, try the log of the values.

## Step: Compare push and pull for one leg.

Start with leg pair L1 only. This is the model of the last lesson. The intercept is the mean of the pulls, 0.92. The second coefficient is the difference, −0.51.

The first figure shows the design matrix, one row for each measurement. Grey is 1 and white is 0. The second shows the coefficients as arrows.

## Step: Add the leg to the model.

Now all legs: `friction ~ type + leg`. The matrix has five columns. Pull and L1 have none, because they are the references.

Follow the arrows. The green one goes to the reference, L1 pull. The purple, pink and light green ones lead to the other legs. The orange one is the push, and it has the **same length** everywhere, −0.78. That is the assumption behind the plus sign.

But some arrows miss their group. For L1 push the model says 0.27, while the mean of the data is 0.41. Five numbers can't match eight means.

(The course's text once calls the second coefficient "the pull effect". It is the effect of the push.)

## Step: Compare two legs with a contrast.

The table compares each leg with L1. What about L3 against L2? Subtract the two coefficients. Such a weighted sum is called a **contrast**, here with weights 0, 0, −1, 1, 0.

The difference is −0.011. Its standard error is *not* the sum of the two standard errors, since both coefficients share the data of L1. `lm_contrast` takes care of that and gives 0.043. So L2 and L3 don't differ noticeably in this model.

## Step: Let each leg have its own push.

Write `type * leg` instead of `type + leg`. This adds three **interaction terms**, such as `typepush:legL3`. Their columns are products of two other columns.

Now the orange arrow is the push for L1 only, −0.51. The yellow, brown and grey arrows show how much further down the other legs go. Eight coefficients, eight groups: each arrow ends at its mean.

Be careful with the names. `typepush` no longer means "the push in general". It means "the push in L1".

## Step: Ask whether two legs differ in their push.

| Question | Weights | Estimate | p |
|---|---|---|---|
| Push against pull in L2 | `typepush` + `typepush:legL2` | −0.618 | 9 × 10⁻¹⁷ |
| Is the push different in L2 and L1? | `typepush:legL2` | −0.104 | 0.21 |
| Is the push different in L3 and L2? | `typepush:legL3` − `typepush:legL2` | −0.280 | 0.0005 |

The last two are **differences of differences**. This is the right way to ask if one effect depends on another. It is wrong to test each leg alone and compare the p-values.

## Step: Ask about all legs at once.

Does the push differ between the legs at all? That is one question about three terms. **Analysis of variance** (ANOVA) answers it. Each row of its table asks how much closer the model gets to the data with this term added.

| Term | Coefficients | Sum of squares | F | p |
|---|---|---|---|---|
| type | 1 | 42.8 | 1180 | 3 × 10⁻¹⁰¹ |
| leg | 3 | 2.9 | 27 | 3 × 10⁻¹⁵ |
| type:leg | 3 | 2.1 | 19 | 2 × 10⁻¹¹ |
| Residuals | 274 left | 9.9 | | |

With the mean alone, the squared errors sum to 57.7. With the type they sum to 15.0, which is 42.8 less. The last test says that the interaction is real.

Each row is compared with the rows above it. So the order of the terms matters when the groups have different sizes.

## Step: Give each group its own mean.

There is a simpler way to write the same model: one coefficient for each of the eight groups, and no intercept. All arrows start at 0.

The contrasts give the same answers as before, −0.618 and −0.280. They are easier to write, because you add and subtract means. This form does not give the ANOVA table, though.

## Common mistakes

- **Comparing p-values.** "Significant in men, not in women" does not show a difference between men and women. Test the interaction.
- **Reading a main effect as general** when the model has an interaction.
- **Adding standard errors.** Use a contrast.
- **Leaving out an interaction that is plain to see in the plot.**
- **Ignoring unequal spread.**

## Your own data

Plot all groups first. Then fit `lm("y ~ a * b", t)`, and look at the last line of `anova("y ~ a * b", t)`. If the interaction matters, report the effect of `a` for each level of `b`, with `lm_contrast(formula, t, {term: weight})`. `lm(formula, t).terms` lists the names.

## Exercises

1. Is the push different in L4 and L3? Give the estimate and the p-value.
2. Fit the full model to the logarithm of the friction. What is the F of the interaction now?
