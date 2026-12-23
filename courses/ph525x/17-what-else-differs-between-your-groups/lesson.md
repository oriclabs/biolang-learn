# What else differs between your groups?

**The question.** A study finds that thousands of genes differ between two populations. Is it their genes, or the year in which the samples were measured?

**Why it matters.** If something else changes together with your groups, you can't tell which of the two made the difference. This is called **confounding**. In genomics, the hidden partner is often the date or the machine. Whole papers have been wrong because of it.

**The goal.** Follow the chapters on confounding and on discovering batch effects: first a famous case about university places, then real gene expression data.

## What you will learn

- How a clear difference can vanish when you split the data.
- How to notice that groups and dates go together.
- How to use principal components to search for batch effects.

## Data

Admissions to six majors in Berkeley in 1973, and 8,793 genes in the blood cells of 208 people. A table from the package GSE5859Subset says on which chromosome each gene lies.

## Step: Compare admissions of men and women.

44.5% of the men were admitted, but only 30.3% of the women. A chi-square test gives a p-value of 10⁻²¹. It can't be chance. Were women treated unfairly?

## Step: Compare them major by major.

| Major | Men | Women |
|---|---|---|
| A | 62% | 82% |
| B | 63% | 68% |
| C | 37% | 34% |
| D | 33% | 35% |
| E | 28% | 24% |
| F | 6% | 7% |

Within the majors the gap is gone. On average over the majors, women do 3.5 points better.

The solution: majors A and B were easy to enter, and most men applied there. Women applied more often to the hard ones. The major is the **confounder**. A result that turns around like this is called **Simpson's paradox**.

The figures with letters show every person, green if admitted. Put together, the men have more green. Split by major, most of the men's green comes from A and B.

The first figure says "percent that applies". The course computes it from the students who were *admitted*, though, not from those who applied. We keep its numbers. The message is the same with both.

## Step: Compare two groups of people, and two years.

The study compared samples of European (CEU) and Asian (ASN, HAN) origin. The table counts them by year:

| Year | ASN | CEU | HAN |
|---|---|---|---|
| 2002 | 0 | 32 | 0 |
| 2003 | 0 | 54 | 0 |
| 2004 | 0 | 13 | 0 |
| 2005 | 80 | 3 | 0 |
| 2006 | 2 | 0 | 24 |

Population and year are almost the same thing. 3,270 of 8,746 genes differ between CEU and ASN, even with Bonferroni's correction.

Now compare CEU samples of 2002 with CEU samples of 2003. The population is the same, and yet 619 genes differ. The year alone changes the results. So the 3,270 genes can't be put down to the population.

## Step: Clean the samples and find their sex.

Two samples have a correlation of 1. The same sample was uploaded twice, so we remove one of them, and also the control probes.

The sex was not recorded. The 21 genes on chromosome Y tell it: their average has two clear peaks. We count 107 women and 100 men.

The course looks up the chromosomes in two large annotation packages. We take them from the table of its own smaller data set.

## Step: Look at all samples at once.

The picture shows the correlation of every pair of samples: red is above 0, blue below. The samples form blocks. Independent samples would give a white picture with a red diagonal.

Next, the share of each principal component. In random numbers of the same size, no component holds more than 0.64%. In the real data the first holds 18.8%, and 24 components lie above 0.64%. Something is behind them.

Draw the first two components and colour the points by population: the groups separate. Colour them by year: they separate as well, and even in the order of the years.

## Step: Ask which components follow the month.

There are 21 months, too many for colours. So draw a boxplot of each component by month. The first component falls steadily from the first month to the last.

To judge all components, ask how much of each is explained by the month. For the first it is 93%. The F-test says that 34 of 206 components follow the month. The last one, number 207, is empty, because every gene was centred.

The line in the last figure is the course's. It uses 206 degrees of freedom for the error. Correct is 186, the samples less the months. The limits are nearly the same.

## Common mistakes

- **Measuring all controls first and all patients later.** Mix the groups within each day.
- **Trusting tiny p-values.** They exclude chance, not confounding.
- **Not recording dates.** You can only check what you wrote down.
- **Hoping that a program can separate what the design has mixed up.** If each group has its own year, nothing can.

## Your own data

Count your samples by group and date first. Then compute the components with `svd` as here, draw them, and colour them by everything you know: date, person, machine, kit.

## Exercises

1. In 1995 Derek Jeter had 12 hits in 48 times at bat, and in 1996 he had 183 in 582. David Justice had 104 in 411 and 45 in 140. Justice was better in both years. Who was better over both years together?
2. Compare ASN and CEU with the samples of 2005 only. How many genes differ with Bonferroni's correction?
