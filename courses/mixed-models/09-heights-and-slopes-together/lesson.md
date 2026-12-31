# Heights and slopes together

**The question.** Do those who start badly improve faster, and does the model know about it?

**Why it matters.** A model with random heights and slopes also estimates how the two go together. That number is easy
to overlook. It says something about the people, it costs data to estimate, and leaving it out is an assumption.

**The goal.** Read the correlation between random effects, and decide whether it may be left out.

## What you will learn

- What the column "Corr" of a mixed model means.
- How three numbers describe the differences between people in every week.
- What the double bar `||` does, and what it does not do.

## Data

45 people trained to hold a plank and were timed in each of ten weeks. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: Who gets better at planking?

Each line is one person. Nearly all improve, by 4.1 seconds a week on average, from 26.7 seconds.

The model gives each person an own height and an own slope. The heights differ by 6.8 seconds between people, the slopes
by 1.6 seconds a week.

## Step: What would we expect if heights and slopes were independent?

The picture shows 45 made-up people with these two standard deviations, drawn independently. The points form a cloud
without a direction. The ellipse holds 90 of 100 such people.

The programs draw their random numbers in different ways, so their points differ. The ellipse is the same.

## Step: What do we see?

The real people lie along a falling line. Who starts low gains fast, and who starts high gains little. The model
estimates this correlation, too: **-0.93**.

That is plausible: beginners have more room to improve. But some of it comes from where the counting starts, as exercise 2 shows.

## Step: What are the three numbers for?

Two variances and one covariance say how much people differ in **every** week, not only at the start. For week 0 it is
6.8 seconds. It falls to 2.5 in week 4, where the lines cross, and rises to 9.8 in week 10.

Without the covariance, the model could only say that people drift apart from the start.

## Step: May the correlation be left out?

With `||` in place of `|`, the model assumes that heights and slopes are independent, and has one number less to
estimate. That helps if there is little data.

Here it is a bad idea. The criterion rises by 65.7 for a single number. The average line stays the same, but the error
of its slope falls from 0.25 to 0.21: the model claims more than it knows.

Leaving the number out does not make the people independent. Their estimated heights and slopes still have a correlation
of -0.82.

## Step: Why do some digits differ from the course?

For the model without the correlation, lme4 warned the course's authors that it had not quite arrived. Three numbers
differ from ours by up to 0.02 percent. The R program here uses another search method, and agrees with BioLang.

## Step: Are these the numbers of the course?

The table compares the remaining numbers with ours.

## Exercises

1. In the sleep study of lesson 2, is the correlation between heights and slopes needed?
2. Count the weeks from the middle of the training, week 5.5. What does the correlation become?
3. How many variances and correlations does a model with four random effects for one group have?

## Common mistakes

- **Using `||` to silence a warning.** It is an assumption about the people. Compare both models first.
- **Reading the correlation without asking where zero is.** Heights are measured where the slope's variable is zero.
- **Using `||` with a factor.** In lme4 it separates numbers only, and the levels of a factor stay correlated.
