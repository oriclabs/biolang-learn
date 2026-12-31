# One line for each group: different height, different slope, or the same?

**The question.** Under trees it gets darker the deeper you go into the wood. Is it the same under conifers and under
broadleaf trees?

**Why it matters.** Very often one thing you measure is a number and another is a group: dose and strain, age and sex,
time and treatment. Then each group has its own line. Two lines can differ in height, in slope, in both, or not at all.

**The goal.** Fit one model for both groups, test the slopes first, then the height, and find the equations of the lines.

## What you will learn

- How a model with a number and a group works.
- How to get each group's line from the coefficients.
- When to drop the interaction.
- What a logarithm can repair.

## Data

Light at 23 places in woods, with the depth in metres and the kind of tree. The yield of clover in 30 fields of three farms, with
the density of yarrow, a weed.

## Step: How dark is it under the trees?

Two clouds, one above the other. The lines, one for each kind of tree, look almost parallel.

## Step: Do the slopes differ?

Ask this first. The interaction `depth:species` has p = 0.39. Nothing speaks for different slopes, so one slope will
do for both.

The table of coefficients describes both lines at once. The first category in the alphabet, broadleaf, is the base. The others are
given as the difference from it. The slope for conifers is -221 - 71 = -292 lux for each metre.

## Step: Which two lines describe the trees?

Fit the conifers alone and you get the same line: 5,014 - 292 x depth. It is a good check that you read the coefficients
correctly.

Without the interaction the two lines share a slope:

    broadleaf: light = 7962 - 262 x depth
    conifers:  light = 7962 - 3113 - 262 x depth

So at every depth it is 3,113 lux darker under conifers.

## Step: May the model be trusted?

With 23 dots the red lines wander, but nothing is far off.

## Step: Does yarrow drive out clover?

The course's exercise. Yes: more yarrow, less clover (p = 0.00002). The farms do not differ, neither in height (p = 0.99)
nor in slope (p = 0.55).

The location-scale plot climbs, though. Fields with a high yield scatter more. One remedy is to take the logarithm of
the yield and fit again. The answer stays the same (p = 0.00002), and the pictures get better, apart from one field that
now stands out. Exercise 3 finds it.

## Step: Are these the numbers of the course?

27 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **One line for all, though there are two clouds.** The depth alone explains 35% of the light, both together 94%.
- **Two separate models, compared by eye.** Only the common model tests whether the slopes differ.
- **Reading the group's coefficient as its intercept.** It is a difference from the first group.
