# Is it the pill, or is it age?

**The question.** People who take statins, pills that lower cholesterol, score lower on a test of thinking. Do the pills
dull the mind? Or are the people who take them simply older?

**Why it matters.** In most real data, several things change together. A model with more than one predictor compares
people who are alike in everything else you measured. It is the most used tool in medical statistics, and it is easy to misread.

**The goal.** Follow the seventh chapter of OpenIntro's biostatistics book: adjust for a confounder, compare several
groups, let a slope differ between groups, and build a model step by step.

## What you will learn

- What "adjusted for age" means, and how it can turn a result around.
- How to read a coefficient when there are several.
- Why codes such as 0, 1, 2, 3 for groups must not be used as numbers.
- What an interaction is.
- How to choose between models without fooling yourself.

## Data

| File | What it holds |
|---|---|
| `prevend.samp.csv` | Thinking test (RFFT), age, statins, education and heart disease of 500 adults, the PREVEND study |
| `nhanes.samp.adult.500.csv` | Cholesterol, diabetes and education of 500 adults in the United States |
| `forest.birds.csv` | Birds in 56 patches of forest in Victoria, Australia |
| `dds.discr.csv` | Support for people with developmental disabilities in California |
| `babies.csv`, `low_bwt.Rdata` | Birth weights, and what is known of the mothers |
| `absenteeism.csv`, `gpa.csv`, `prison.csv` | School days missed, grades, and an experiment with prisoners |
| `cherry.csv`, `antibiotics_2010.Rdata` | Cherry trees, and antibiotics in 621 counties of China |

## Step: See why age matters.

Red points are people who take statins. They sit to the right: the users have a median age of 61, the others 51. And scores
fall with age.

So age goes with the pills *and* with the score. That makes it a **confounder**. Now look between two dashed lines, where people have about the same age.
There the red points are no lower than the blue ones.

## Step: Adjust for age.

With statin use alone, users score 10.05 points lower, p = 0.0005. That looks like harm. Add age to the model:

predicted RFFT = 137.88 + 0.85 × statin user − 1.27 × age

Each coefficient now says what changes when *only that predictor* changes. Between two people of the same age, the user is
predicted to score 0.85 points *more*, and with p = 0.74 that could well be nothing. The harm was age.

At 67 the model predicts 52.73 without statins and 53.58 with them. Ten years more cost 12.7 points.

**Say it like this.** "Statin users had lower scores, but after adjusting for age there was no significant association."
And don't say that thinking declines with age. These people were tested once. The older ones may also have had less schooling.

## Step: Check the residuals.

You can't draw a line through five dimensions, but every person still has one prediction and one residual. Plot the residuals:

- against each numeric predictor, to find a curve
- against the prediction, to see whether the spread is steady
- on a normal probability plot

For statins and age all three look good. For the support paid in California, by ethnicity and age, they don't. The
residuals form clear shapes, and the largest are far too large. A straight line in age is the wrong model there, whatever its R².

## Step: Count what each predictor adds.

R² is still the share of the variance the model explains. It rises from 0.024 with statins alone to 0.285 with age.

But R² never falls when you add a predictor, not even a useless one. **Adjusted R²** charges for each:

adjusted R² = 1 − (variance of the residuals / variance of y) × (n − 1) / (n − p − 1)

with n people and p predictors. Here it is 0.282, hardly less. Use it to compare models. Only R² itself is "the share explained".

## Step: Test the model and predict with it.

A model of statins and gender gives four groups and four means: 70.41 and 71.02 without statins, 60.44 and 61.05 with.

Each coefficient has a t-test against 0, with n − p − 1 degrees of freedom. The **F-test** asks about all of them at once:
is *any* of them not 0? For statins and age F = 99.1, so yes. It doesn't say which one.

For a statin user of 67, the average is between 49.2 and 58.0, and one new person between 7.8 and 99.4. (The book prints 57.6 for
the prediction, which its own example gives as 53.58, and 58.9 for the upper end of the average.)

## Step: Give each category its own number.

Education has four levels. The model takes one as the **reference**, here primary school, and gives each of the others its difference from it:

| | Coefficient | Predicted mean |
|---|---|---|
| Primary | (the intercept) | 40.94 |
| Lower secondary | +14.78 | 55.72 |
| Higher secondary | +32.13 | 73.07 |
| University | +44.96 | 85.91 |

These are simply the means of the four groups.

The file codes the levels 0, 1, 2 and 3. If you use the codes as numbers, the model believes every step is worth the same, 15.16 points. The real steps
are 14.8, 17.4 and 12.8. Text columns are safe. For codes, write `factor(column)` in the formula.

## Step: Adjust for more than age.

People with more schooling score higher, and may see doctors more. People with heart disease get statins, and heart disease can harm the brain. Add both.

Now statin users score 4.69 points *more* than others of the same age, schooling and heart health, p = 0.056. From −10 to +0.9 to +4.7:
the answer depends on what you adjust for. R² is 0.436.

Is that the truth at last? Nobody knows. What was not measured can't be adjusted for. That is called **residual confounding**, and only a randomized trial removes it.

## Step: Let the slopes differ.

So far, a year of age costs the same for everyone. The first plot shows such a model for cholesterol: two parallel lines, with and
without diabetes.

The second lets each group have its own slope, with an **interaction**, age × diabetes:

- without diabetes: 4.70 + 0.0096 × age
- with diabetes: 6.41 − 0.0238 × age

The interaction is −0.0335 with p = 0.007. Cholesterol rises with age without diabetes, and falls with it. A
likely reason is that older people with diabetes are often given statins.

Keep it in proportion: this model explains 3% of the differences in cholesterol, and there are too many large residuals above the line.

## Step: Explore before you model.

Now there is no main suspect. The question is what goes with the number of birds in a patch of forest. Four steps: explore, fit a first model, compare, check.

- The number of birds has two peaks, but no skew to worry about.
- Area, the two distances and the years of isolation have long upper tails. Their logarithms behave.
- Birds go with area (r = 0.74) and with years of isolation (−0.48), hardly with the distances (0.13 and 0.12).
- The two distances go with each other (0.60). A model seldom needs both.

(The book speaks of 57 patches. The file has 56. It also gives the distances in kilometres, up to 4,426. They must be metres.)

## Step: Choose a model.

Start with area, altitude, isolation and grazing. Then change one thing at a time and watch adjusted R²:

| Model | R² | Adjusted R² |
|---|---|---|
| First model | 0.728 | 0.688 |
| Without altitude and isolation | 0.727 | 0.700 |
| … and grazing only as heavy or not | 0.724 | **0.714** |
| … and area × heavy grazing | 0.725 | 0.709 |
| Every predictor | 0.729 | 0.676 |

Two predictors do the work of six:

predicted birds = 15.37 + 3.18 × log area − 11.58 if heavily grazed

A patch 2.7 times as large has about 3 birds more. The model with everything has the highest R² and the lowest adjusted R².

**A rule of thumb:** at least 10 rows for each coefficient. With 56 patches that is five. The full model has ten.

One warning. We merged four grazing levels *after* seeing that they were alike. The p-values don't know that, so they are too kind.

## Step: Check the model you chose.

Most predictions are within 5 birds, but some are off by 10 to 16. They happen at middling areas, so no simple warning such as "don't trust it for small patches" will do.
For heavily grazed patches (red) the model does better, with one exception.

The full model's residuals are no better. Something else that matters was not measured.

## Step: Find the ANOVA inside the model.

The ANOVA of the four schools gives F = 73.30. The F-test of the regression gives F = 73.30, with the same degrees of
freedom. They are one test: "all means are equal" is the same as "all differences from the reference are 0".

ANOVA puts the overall answer first. Regression shows the size of each difference, and lets you add other predictors.

## Step: Practise on weights, days and trees.

- **Babies.** Children of smokers weigh 8.4 oz less, at the same length of pregnancy, first birth or not, mother's age, height and weight. Remove one predictor at a time: only without the mother's age does adjusted R² rise, from 0.2541 to 0.2548. So age goes first.
- **Same rows, please.** 62 rows with a gap are left out. We compare the smaller models on the same 1,174 births. The book lets each model use every row it can, so its numbers differ a little. Models of different rows can't be compared.
- **Toxemia.** On its own, toxemia seems to do nothing (+8 g, p = 0.91). At the same length of pregnancy, babies are 207 g lighter with it. The mothers with toxemia had longer pregnancies in this sample, and that hid the harm. A confounder can hide an effect as well as create one.
- **Days absent.** Only the background of the children matters. Without learner status the adjusted R² rises.
- **Cherry trees.** Height and diameter explain 95% of the volume. One tree has 2.18 cubic feet more than predicted.
- **Grades.** Nothing predicts them here. The adjusted R² is below 0, which means worse than no model.

## Step: Practise on categories and slopes.

- **Prisoners.** With the therapeutic tape the score fell 9.4 points more than without a tape, p = 0.015. The same difference appears when the score before is a predictor (−9.7).
- With an interaction, the score after follows the score before one for one without a tape (slope 1.28), but not with a tape (0.29 and 0.27). The tape helped those with high scores most.
- **Poverty.** Each level of education has a higher ratio of income to the poverty line: 1.46 at the lowest, 3.95 with a college degree.
- **Statins once more.** Does the effect of age differ for statin users? The interaction has p = 0.32: no sign of it.
- **Antibiotics.** Counties with more graduates use more, but less steeply in metropolitan areas (0.39 against 0.57). Population density is so skewed that it needs a logarithm.

## Common mistakes

- **Reading a coefficient on its own.** It is always "with the other predictors held still".
- **Using codes as numbers.** Group 3 is not three times group 1.
- **Reading the main effects of an interaction.** Diabetes adds 1.72 at age 0, where nobody is. Compare the lines at real ages.
- **Choosing by R².** It always votes for the bigger model.
- **Calling an adjusted result causal.** Adjustment only covers what was measured.

## Your own data

One row for each person or sample, one column for each variable. Then `lm("outcome ~ a + b", table)`. Use `a * b` for an interaction,
`{reference: {group: "control"}}` to choose what the others are compared with, and `{residuals: true}` for the residuals. `lm_predict` predicts new rows.

## Exercises

1. For the birth weights the book gives a variance of 332.57, of the residuals 249.28, with 1,236 births and 6 predictors. What is the adjusted R²?
2. Wasps with more of the bacterium *Wolbachia* laid more eggs: coefficient 4.28, standard error 1.25, 34 degrees of freedom. What is the 95% interval?
3. Vitamin D in Thai schoolchildren: 97.7709 − 3.0156 × age − 16.2848 × boy + 2.9369 × age × boy. What does it predict for a girl and a boy of 10?
