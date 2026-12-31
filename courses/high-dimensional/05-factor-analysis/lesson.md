# Factor analysis

**The question.** Are there a few hidden causes behind what we measure?

**Why it matters.** Some things cannot be measured directly, such as intelligence, pain, or how aggressive a tumour is. We measure what they leave behind. Factor analysis asks whether a few hidden **factors** would explain why the measurements go together.

**The goal.** Explain the correlations of five measurements with one factor, then with two, and test whether that is enough.

## What you will learn

- How factor analysis differs from principal components.
- What loadings, communality and uniqueness are.
- How to test the number of factors.

## Data

Measurements of 97 men before an operation for prostate cancer: `lcavol` is the volume of the tumour, `lweight` the weight of the prostate, `lbph` the amount of harmless growth, `lcp` how far the tumour
has grown out of the prostate, and `lpsa` a protein in the blood (PSA). The leading `l` says that these are logarithms. 

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/05-factor-analysis.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Is one hidden factor enough?

A **loading** says how strongly a variable depends on the factor. The volume of the tumour does so most (0.92). The **uniqueness** is the part of a variable that no factor explains. For `lbph` it is 0.99.

The test asks whether the correlations differ from what one factor would give. The p-value is 0.00002, so one is not enough.

## Step: Are two enough?

Now the p-value is 0.88. That does not prove that there are two, but nothing speaks against it. Three factors cannot be told from five variables, because there would be more unknowns than correlations.

The factors are **turned** so that each variable depends mainly on one of them. This makes them easier to read and explains neither more nor less.

## Step: What do the factors stand for?

`lcavol`, `lcp` and `lpsa` depend on the first: the tumour. `lweight` and `lbph` depend on the second: the size of the prostate. Such names are our reading. The method does not know them.

## Step: How well do two factors explain the correlations?

For each pair we multiply the loadings and add them up. The result is close to the correlation for all ten pairs.

The loadings themselves are a little off those of the course, by 0.002 at most. The course's program ends its search and its turning earlier. Asked to go on, it gives ours.

## Step: Are these the numbers of the course?

The chi-square values, the p-values and the numbers for one factor all agree.

## Exercises

1. Which variable is explained worst by two factors?
2. Do the uniquenesses change when the factors are not turned?
3. How many factors can be told from six variables at most?

## Common mistakes

- **Mixing it up with principal components.** Components describe all variance. Factors explain only what the variables share.
- **Believing in a factor because it has a name.** You gave it the name.
- **Taking a large p-value as proof.** With few patients even a wrong number of factors passes.
