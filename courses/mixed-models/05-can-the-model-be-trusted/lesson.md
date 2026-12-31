# Can the model be trusted?

**The question.** Do the numbers of a mixed model mean what they seem to mean?

**Why it matters.** Every model gives an answer, also when it does not suit the data. The p-values and errors hold only
if its assumptions do, at least roughly. A few pictures show that quickly.

**The goal.** Check a mixed model, find the rows that disturb it, and recognize a model that is beyond repair.

## What you will learn

- Which pictures to look at, and what for.
- What a mixed model assumes about the groups.
- How to let a model make up data, and why that is a hard test.

## Data

The sleep study and the dragons of the earlier lessons, and the fruits of 625 plants of *Arabidopsis*, which come with
the R package lme4. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: Do the residuals look like noise?

What the model leaves unexplained should have no pattern:

- **Is a line right?** The residuals should scatter around zero from left to right. The blue trend wavers a little.
- **Is the scatter even?** The second trend should be flat. It rises and falls again, but not much.
- **Normal residuals?** The points should follow the line. In the middle they do, at the ends they do not.

Three residuals lie more than three standard deviations out. Two of them belong to person 332: one day much slower and
one day much faster than expected.

Some assumptions no picture shows. The outcome must be a continuous number, and rows of different groups must not
depend on each other. That follows from how the data was collected.

## Step: Are the people normal, too?

A mixed model assumes that the heights and slopes of the persons come from a normal curve. There are 18 of each, one
for each person, and both sets follow their lines well.

The table adds the test of Shapiro and Wilk. It finds nothing against the persons (p = 0.43 and 0.90), but it does
against the residuals (p = 1e-9), because of those three. Do not decide by this test. With many rows it reports the
smallest deviation, and with few it misses large ones.

## Step: Could the model have made this data?

A model describes how data comes about, so it can make some. The thin lines are 30 sets of made-up reaction times, the
thick line is the real one. If the thick line looks like one of the thin ones, the model has understood the data.

It nearly does. The real curve has a shoulder on its right side, near 350 ms, that few of the others show. The course's picture is made in the
same way, with other random numbers.

## Step: Does one person decide the result?

With grouped data the question is less whether one row matters than whether one group does. So the model is fitted 18
more times, each time without one person. This check is our addition.

The slope stays between 9.8 and 11.3 ms a day, well within its standard error of 1.5. Person 332, with the strange
residuals, hardly moves it. Leaving this person out lowers the remaining scatter from 25.6 to 21.8.

## Step: How do the dragons do?

Better than the sleepers: an even cloud, and residuals that follow the line. Only the ends of the trends bend a little,
where there are few dragons.

## Step: What does a bad fit look like?

Plants were clipped or not, and fed or not, and their fruits counted. The model has everything that was recorded, with
populations and genotypes as random effects. The program warns first: the fit is singular.

Then look at the pictures. The scatter grows from left to right, and the residuals leave the line on the right by far.
The straight edge at the lower left comes from the 126 plants without any fruit. For 68 plants the model expects fewer
fruits than none.

No other choice of random effects repairs that. Fruits are **counts**, and a model for continuous numbers is the wrong
kind. Lesson 8 has the right one.

## Step: Are these the numbers of the course?

This chapter prints only pictures. But the summaries in the chapter before it list the quartiles of the scaled residuals
for three models, and these are compared here.

In the Python program the plants have populations as their only random effect. The variance between genotypes comes out
as zero, so the model is the same.

## Exercises

1. How many of the 180 residuals would a normal curve put beyond 3 standard deviations, and how many are there?
2. Leave out person 308. By how much does the slope change, measured in its standard error?
3. Take the logarithm of the number of fruits plus one. Does the model of the plants still expect less than none?

## Common mistakes

- **Deciding by a test of normality.** Look at the picture and ask whether the deviation matters.
- **Deleting rows that do not fit.** First find out what happened. Then report the result with and without them.
- **Repairing a wrong kind of model with more random effects.** Counts need a model for counts.
