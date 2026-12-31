# Five thousand tests at once

**The question.** Which of 5,000 sites of the DNA change with age?

**Why it matters.** One test at the 5 percent level is wrong once in twenty times when there is nothing to find. 5,000 tests then give about 250 false finds. Studies of genes, proteins and methylation all have to deal with this.

**The goal.** Test every site, see what chance alone would give, and decide which finds to believe.

## What you will learn

- How the tests of thousands of sites can help each other.
- What a volcano plot shows.
- How Bonferroni and Benjamini-Hochberg differ.
- Why you should ask what else differs between the samples.

## Data

**DNA methylation** of 37 blood samples: small chemical marks on the DNA, measured at 5,000 places, which we call sites. Values above zero mean that a site is mostly marked, values below that it is
mostly free. The age of each donor is known. 

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/02-high-dimensional-regression.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Does one site change with age?

We draw a line through the values of the first site. It rises by 0.009 a year, but the points lie far around it (p 0.38). No sign of a change here.

## Step: What about all sites?

We do the same for all 5,000 sites. With only 37 samples the scatter of each site is poorly known. The method of the R package limma therefore lets the sites **borrow** from each other: very small and very large scatters are moved towards the common one.

In the volcano plot each point is a site. To the left are sites that lose methylation with age, to the right those that gain it, and higher means a smaller p-value.

## Step: Do smokers differ?

Only 7 donors smoke. 71 sites have p-values below 0.05, fewer than the 250 that chance would be expected to give. There is nothing to see here.

## Step: What does chance alone give?

We hand each sample the age of another one. Any true connection is gone, yet 316 sites have p-values below 0.05.

## Step: Which p-values can we believe?

| Method | What it promises | Sites for age |
|---|---|---|
| none | nothing for 5,000 tests | 826 |
| Benjamini-Hochberg | about 5 percent of the finds are false | 44 |
| Bonferroni | most likely not one find is false | 4 |

For smoking and for the exchanged ages both methods leave nothing, as they should. The picture shows what each method makes of a p-value.

## Step: Could it be the kind of cell?

The course stops here. But the samples are not simply blood: each holds **one kind** of blood cell, as the record of the data at GEO says. The kinds look very different, since methylation helps to decide what a cell becomes: 3,118 of the 5,000 sites differ between them after Benjamini-Hochberg.

The donors of the B cells are 40 years old on average, those of the neutrophils 27. So a site that marks B cells may look as if it changed with age. And the differences between kinds hide true changes behind a large scatter.

With the kind of cell in the model, age is judged **within** a kind. Then 365 sites remain instead of 44, and 12 instead of 4 after Bonferroni.

## Step: Are these the numbers of the course?

All 35 numbers agree. They belong to the course's model, which has age alone.

## Exercises

1. How many of the 44 sites lose methylation with age?
2. How many of 5,000 sites are expected below 0.05 by chance alone?
3. By how much does cg06493994 change in 50 years?

## Common mistakes

- **Showing p-values without saying how many tests were made.** Five false finds in a hundred is normal.
- **Taking "not significant" for "no effect".** With 7 smokers only a very large effect would be seen.
- **Leaving out what else differs.** The kind of cell, the day of the measurement or the hospital can look like an effect of age.
