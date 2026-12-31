# Counting things: Poisson regression

**The question.** How does the number of plant species grow with the size of an island? And did a law about seat belts lower the number of deaths on the
road?

**Why it matters.** Species, cells, reads, accidents: much of biology is counted. Counts are whole numbers and never negative, and large
counts scatter more than small ones. A straight line knows none of this.

**The goal.** Fit a Poisson regression, read its coefficients as factors, and find out whether it fits.

## What you will learn

- When a Poisson model is the right start.
- How to read a coefficient on the scale of the counts.
- How to measure dispersion.
- How a tiny p-value and a bad model go together.

## Data

The number of plant species on 35 islands, and the monthly deaths of drivers and passengers on British roads from 1969 to 1984.

## Step: Do larger islands have more species?

Yes, and the points bend upwards: the more area, the more each further km2 adds.

## Step: How does a model of counts work?

It has the same three parts as a logistic model, with other choices:

- **Distribution:** Poisson. Its variance equals its mean.
- **Linear predictor:** b0 + b1 x area.
- **Link:** the logarithm, so the expected count is exp(b0 + b1 x area) and cannot be negative.

Effects multiply. Each km2 more multiplies the number of species by 1.036, which is 3.6 percent more.

## Step: What does the curve look like?

It bends like the points: 99 species on 10 km2, 412 on 50 km2.

## Step: Is the scatter that of a Poisson distribution?

Divide the Pearson chi-square by the residual degrees of freedom. For a Poisson distribution the result is close to 1. Here it is 0.92, and
the test of the deviance gives p = 0.60. No sign of trouble.

## Step: Did the seat belt law save lives?

Fewer people died after the law of 1983. But the deaths had been falling for years, so the box plot alone proves nothing. The model with the year says 1.6 percent
fewer each year. Exercise 2 puts both into one model.

## Step: Can you believe that model?

Not its p-values. The scatter is 4.5 times what a Poisson distribution allows, and the test of the fit gives p = 3e-84. The errors are too small by about the
square root of 4.5.

The model also knows nothing about the months, though more people die in winter. The next lesson shows what to do when counts scatter too much.

## Step: Are these the numbers of the course?

25 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Reading p = 5e-31 as a sign of a good model.** It compares the model with no model at all.
- **Taking the logarithm of the counts and fitting a line.** Zeros have no logarithm.
- **Forgetting the effort.** Twice the area searched, or twice the reads, gives twice the counts. Give the model that number as an exposure.
