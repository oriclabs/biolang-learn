# Groups inside groups

**The question.** Patients are treated by doctors, and doctors work in hospitals. How does a model take in both?

**Why it matters.** Data often has several levels: cells in slices in animals, pupils in classes in schools. Leaving a
level out brings back the mistake of lesson 1. And one careless habit, giving the same name to different things, makes a
program fit the wrong model without a word.

**The goal.** Fit nested random effects, place random slopes where they belong, and check the number of groups.

## What you will learn

- What nested means, and how to see it in a table.
- At which level a slope may differ.
- Three ways to deal with names that repeat.

## Data

Two made-up sets of 300 patients, the strength of a paste from 30 casks, 270 chocolate cakes, and nerve fibres from the
brains of six cats. The pastes and the cakes come with the R package lme4. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: Which groups sit inside which?

A group is **nested** in another if each of its members belongs to only one there. Every doctor works in one hospital,
and every hospital has six doctors. So doctors are nested in hospitals, and patients in doctors.

## Step: How is a model with three levels written?

With one random effect for each level: `(1 | doctor) + (1 | hospital)`. Surgery scores 6.2 higher. Doctors differ, with
a standard deviation of 1.5. Hospitals hardly do, 0.4.

## Step: Where may a slope differ?

A slope may differ between groups only if the column varies **within** the groups. Here every doctor gives both
treatments, so the effect of surgery may differ between doctors, and between hospitals as well.

The error of the treatment grows from 0.59 to 1.13. The effect of surgery varies from hospital to hospital, and there
are only five hospitals.

In the second data set each doctor gives only one treatment. Then no doctor can show a difference, and the slope is
possible for hospitals only. If each hospital offered one treatment, there would be no slope at all.

## Step: What if names repeat?

Ten batches of paste came in three casks each, and the casks are called a, b and c in every batch. So `(1 | cask)`
believes that there are three casks, and that cask a of one batch has something to do with cask a of the next. There is
no error message. The table of groups shows it: 3 casks where there are 30.

Three ways to say it right give the same fit:

- a column with a name of its own for each cask, which is the safest,
- `(1 | batch) + (1 | batch:cask)`,
- `(1 | batch/cask)`, which is short for the second. The order matters.

The conclusion turns around. In the wrong model the paste differs between batches. In the right one it differs between
casks: 8.4, against 1.7 between batches.

## Step: Does the recipe of a cake matter?

In 1938 Frances Cook mixed 15 batches of batter for each of three recipes, and baked six cakes of each batch at
different temperatures. Then she measured at which angle a cake breaks. The replicates are numbered 1 to 15 for each
recipe, so there are 45 batches, not 15.

The recipe is a fixed effect: there are only three, and the question is about them. Leaving out one thing at a time
shows that the batches and the temperature matter, and the recipe does not (p = 0.52). A tender cake needs heat, not a
special recipe.

The last table describes the six temperatures by a straight line, a bend, and so on, five shapes in all. R does this
by itself for a column with ordered levels. Here the program builds the five columns in sight. Only the straight line
and, less so, the third and fourth shape stand out.

## Step: How long are the fibres?

Slices were cut from the brains of six cats at different depths, and the fibres in them measured. Slices are numbered
anew for each cat, so the model needs `cat:slice`. The depth varies between slices, not within them. A slope can
therefore differ between cats, not between slices.

Fibres are 1.7 micrometres longer with each micrometre of depth. The first picture has parallel lines, one for each cat.

In the course, the model with a slope for each cat does not converge, and the simpler one is used. The data allows it,
though: BioLang finds the fit, and so does lme4 with another optimizer. The criterion falls by 9. The second picture
shows these slopes. Whether six cats are enough to speak about slopes is still a fair question.

## Step: Why do some digits differ from the course?

For the hospital model lme4 stopped at 1834.1323347, and the best value is 1834.1323340. The variances differ by up to
0.2 percent.

Two numbers have another reason. R itself holds 1719.0519 for the AIC of the cakes, as we do, and shows 1719.0. It rounds
in two steps: first to 1719.05, then to 1719.0. The same happens to 96.6365.

## Step: Are these the numbers of the course?

The remaining numbers agree to the last printed digit.

The Python program leaves out the random slopes of this lesson. In statsmodels a second level cannot have a slope that
is correlated with its height.

## Exercises

1. Take the temperature of the cakes as a number. By how much does the angle grow with 10 degrees more?
2. What would the model believe if `replicate` were used as the group, without the recipe?
3. In the paste data, is it the batch or the cask that makes the difference?

## Common mistakes

- **Not checking the number of groups.** It is the quickest way to notice a wrong model.
- **Reusing names such as 1, 2, 3 in every group.** Give each thing its own name when you record the data.
- **Asking for a slope that no group can show.** The column must vary within the group.
