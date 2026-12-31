# A line for each person

**The question.** How much slower do people react after each night of too little sleep, and is it the same for everybody?

**Why it matters.** One line through all the points describes nobody in particular. Eighteen separate lines describe
everybody and say nothing about people in general. A mixed model stands between the two.

**The goal.** Fit random intercepts and random slopes, read the output, and understand shrinkage.

## What you will learn

- What `(1 | person)` and `(1 + day | person)` mean.
- How to read variances, standard deviations and the correlation between random effects.
- Why the lines of a mixed model lie closer together than lines fitted one by one.

## Data

The reaction times of 18 people, in milliseconds, on ten days with only three hours of sleep a night (Belenky and
others, 2003). The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: What do the measurements look like?

One line for all says that the reaction takes 10.47 ms longer with each day. But every person was measured ten times,
so the 180 rows belong together in tens.

## Step: What if every person has a height of their own?

`Reaction ~ Days + (1 | Subject)` gives each person a **random intercept**: a line that is higher or lower, but as
steep as everybody's. The black line is the one for all, the blue one is the person's.

The fixed effects still describe people in general. The slope is 10.47 as before, and its error falls to 0.80, since
the differences between people no longer count as noise. The model does not list the 18 heights as results. It
estimates how much they vary: a standard deviation of 37 ms between people, beside 31 ms within them.

## Step: What if every person has a slope of their own, too?

With `(1 + Days | Subject)` the red lines may also be steeper or flatter. Look at person 308, who slows down much
faster than most, and at person 335, who does not slow down at all.

The error of the slope rises to 1.55. That is not a loss: if people differ in how they react, then 18 people tell less
about people in general than 180 rows seemed to. The slopes vary with a standard deviation of 5.9 ms a day.

The correlation of 0.07 says that those who start slow do not get slower any faster.

## Step: And slopes without heights?

`(0 + Days | Subject)` lets the slopes differ but starts everybody at the same point. It is possible, and rarely
sensible. Here people clearly differ on day 0. What this model cannot place anywhere ends up in the variance that is
left, 842 in place of 655.

## Step: What is shrinkage?

The green points are lines fitted to each person alone. The red points are the same persons in the mixed model. All
move towards the middle, the outer ones most. The slopes run from -2.9 to 21.7 alone, and from -0.3 to 19.7 in the model.

This is **shrinkage**. Ten measurements of one person are uncertain, and what we know about the other 17 makes an
extreme value less believable. It helps most where a group has few rows. It also means that a single odd group moves
the whole picture less.

## Step: Are these the numbers of the course?

The table compares the numbers that the course prints with ours. It prints the variance between people once as 612.10
and once as 612.1. The exact value is 612.09.

## Exercises

1. Which person slows down most with each day, and which one does not slow down at all?
2. Between which two values do the slopes of 95 percent of all people lie, if they follow the normal curve?
3. Write the same model without the 1. Does it change?

## Common mistakes

- **Leaving out the random slopes because the model is simpler.** If groups differ in their slopes, the error of the
  fixed slope comes out too small.
- **Reading a variance as a standard deviation.** Only the standard deviation has the unit of the measurement.
- **Taking the lines of single groups for measurements.** They are estimates that lean towards the average.
