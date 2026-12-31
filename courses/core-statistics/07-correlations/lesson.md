# How closely do two things go together?

**The question.** Four numbers for each US state: murders, assaults, robberies and the share of people in towns. Which
of them go together, and how closely?

**Why it matters.** Before you build a model you want to know which columns say the same thing. A correlation is one
number between -1 and 1 for each pair. It is quick to compute for hundreds of pairs, and easy to misread.

**The goal.** Compute two kinds of correlation, show them as a picture, and find out why they sometimes disagree.

## What you will learn

- What Pearson's *r* measures: how near the dots are to a straight line.
- What Spearman's *rho* measures: whether one goes up when the other does, straight or not.
- How to show a whole matrix of correlations.
- What one extreme state can do to *r*.

## Data

The same two tables of the 50 US states as in the [lesson before](../06-linear-regression/).

## Step: Which of these four numbers go together?

Look first. Murder and robbery rise together. Assault and town share show a shapeless cloud. Four columns make six
pairs, and small plots side by side show them all.

## Step: How closely, in one number?

Pearson's *r* is 1 for dots exactly on a rising line, -1 on a falling one, and 0 when a line tells nothing. Murder and
assault have 0.80, the strongest pair. Murder and town share have 0.07.

In the picture, light squares are strong pairs. The diagonal is 1: every column agrees with itself.

## Step: And by ranks?

Spearman's *rho* takes the ranks of the values and computes the same number from them. All six values are a little
higher here, but the order of the pairs stays the same.

## Step: Which pairs of the states' numbers are strongest and weakest?

Eight columns make 28 pairs, too many to compare by eye. Sort them:

- Life expectancy and murder have the lowest *r*, -0.78.
- Illiteracy and murder have the highest, 0.70.
- Population and area are nearest to 0, with 0.02.

## Step: Where do the two coefficients disagree?

Most with the area. Area and income have *r* = 0.36 but *rho* = 0.06. The last plot shows why: one dot far to the right
is Alaska, twice as large as the next state and with a high income. *r* follows it. For *rho* Alaska is just the
largest of 50.

Exercise 2 leaves Alaska out. Nothing remains of the correlation.

## Step: Are these the numbers of the course?

18 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Taking r = 0 for "no connection".** Dots on a perfect U have *r* = 0.
- **A matrix without plots.** Four quite different clouds can have the same *r*.
- **Picking the largest of many correlations and testing it.** The largest of 28 is large partly by luck.
