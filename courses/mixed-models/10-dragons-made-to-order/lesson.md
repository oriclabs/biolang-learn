# Dragons made to order

**The question.** How do you make data with groups, and what is it good for?

**Why it matters.** With real data nobody knows the truth. With simulated data you do, because you wrote it down. So
you can test whether a model finds it, and whether a planned study is large enough, before anybody climbs a mountain.

**The goal.** Simulate the dragons of lesson 3 with nested and crossed groups, and use such data to plan a study.

## What you will learn

- How to turn a design into numbers: averages, slopes and standard deviations.
- How to make random effects that go together.
- How to estimate the power of a study by simulating it many times.

## Data

None: we make it. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: What does a study look like before it exists?

Five mountains with 7 caves each, and 30 dragons in each cave: groups inside groups. Six researchers test dragons from
everywhere, so they cross the rest. That makes 1,050 dragons.

Then come the effects. A dragon scores 70 on average, half a point more for each unit of wingspan, and 12 more with
metallic scales. Last come the standard deviations: how much mountains, caves, researchers and dragons differ.

## Step: How does a computer roll dice?

It calculates. Each number follows from the one before, and only looks random. Whoever starts from the same number, the
**seed**, gets the same dragons.

BioLang, R and Python have different generators, so the same seed gives different numbers. In your own work use `rnorm` with
`set_seed`. Here all three programs contain the same small generator, so that their results can be compared. It is good
enough for this lesson, not for research.

## Step: How can a mountain differ in three ways at once?

Each mountain has its own average, its own slope for the wingspan, and its own effect of the scales. These go together:
on mountains with clever dragons, the wingspan matters more.

Draw three independent numbers, and let the second take over a part of the first, and the third a part of both. How
large these parts are follows from the correlations. This is called the **Cholesky** decomposition. R users get it from
`mvrnorm` in the package MASS.

The table shows 5,000 mountains made in this way. Their correlations are close to those we wanted.

## Step: How is a dragon made?

In two steps. First comes the expected score: the average, plus what its mountain, cave and researcher add, plus the
effects of its wingspan and scales. Then comes its own deviation from that.

The caves get numbers from 1 to 35, not from 1 to 7 on each mountain, so that no two share a name.

## Step: Do they look as planned?

Always draw the data first. The scores rise with the wingspan at a different pace on each mountain. Metallic dragons
score higher on some mountains, and on others they mix with the rest, just as the recipe says.

## Step: Does the model find what we put in?

The model has the same parts as the recipe. It finds the dragons' own scatter very well (9.8 for 10), because there are
1,050 of them. It finds the scatter of the mountains less well (5.8 for 8), because there are only five.

The effect of the scales comes out as 7.4 in place of 12, with an error of 4.5. That is no mistake of the model. Five
mountains are few, and the error says so.

The course made its dragons in the same way with R's generator and got 16.2 with an error of 5.1. We made these dragons in R, too, and
BioLang's model gives the course's numbers to three digits or more.

## Step: How many mountains does a study need?

Simulate the study 100 times, and count how often it finds the effect we put in. That is its **power**. This study is
smaller: 4 caves on each mountain, and 5 dragons in each cave.

With 4 mountains it finds the effect in 15 of 100 cases, with 8 in 62, and with 16 in 94. More dragons in each cave would
help much less, because the effect itself differs between mountains and caves.

With 100 rounds these numbers are only rough, by up to 10. Use 1,000 for a real plan.

The Python program makes the same dragons but does not fit them: statsmodels has no direct way to combine crossed groups
with slopes that go together.

## Exercises

1. How often does a study with 8 mountains find an effect that does not exist?
2. How often does a linear model without groups find it?
3. How often is an effect twice as large found?

## Common mistakes

- **Forgetting that a simulation believes you.** If the assumed scatter is too small, so is the planned study.
- **Counting dragons in place of mountains.** The power follows the number of the largest groups.
- **Trying seeds until the result looks good.** Choose one, and keep it.
