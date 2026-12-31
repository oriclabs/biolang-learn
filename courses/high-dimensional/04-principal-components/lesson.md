# Principal components

**The question.** Can many columns be seen as a few?

**Why it matters.** Nobody can look at 22,000 genes at once. Principal components turn them into a few new columns that keep as much of the differences between samples as possible. It is the first picture in most studies of genes.

**The goal.** Do it with five columns where we can follow it, then with the genes of 91 tumours.

## What you will learn

- When to scale the columns first.
- How many components to keep.
- What loadings and scores are.

## Data

Measurements of 97 men before an operation for prostate cancer: `lcavol` is the volume of the tumour, `lweight` the weight of the prostate, `lbph` the amount of harmless growth, `lcp` how far the tumour
has grown out of the prostate, and `lpsa` a protein in the blood (PSA). The leading `l` says that these are logarithms. We use these five.

The second file holds the activity of 22,215 genes in the tumours of 91 women with breast cancer.

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/04-principal-component-analysis.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Why do the units matter?

The variance of `lbph` is 2.1 and that of `lweight` 0.25. Principal components look for large variance, so `lweight` would hardly count, only because of how it is measured. We therefore **scale** each column to a variance of 1.

## Step: How much does each component explain?

The first explains 49 percent of all variance and the second 27. Two new columns thus hold three quarters of what five did. In a **scree plot** one looks for the bend after which little is gained.

## Step: What are the components made of?

Each patient has a **score** on each component: a point in the picture. Each variable has a **loading**: an arrow. Volume, spread and PSA point the same way, so the first component is about how large the tumour is. Weight and harmless growth point another way: the size of the prostate itself.

The sign of a component means nothing. Two programs may give opposite ones, so we turn each such that its largest loading is above zero.

## Step: What about thousands of genes?

The fifth of the genes with the least variance is left out. All genes are measured on the same scale, so we do not scale them. The first two components explain 43 percent, and 20 components 75 percent.

## Step: Do the components know the disease?

The components were made without knowing anything about the women. In the picture there are two clear groups. The tumours of grade 3, the worst, tend to lie low on the second component.

Most tumours whose cells carry the receptor for oestrogen lie in the right group, but by no means all, and there are others with it on the left. So the table of the patients does **not** explain the gap. When a picture shows two groups that nobody expected, ask how the samples were handled before you think of biology.

## Step: Which genes make the first component?

The gene probes with the largest loadings count most. Even the largest is only 0.04: the component is made of thousands of genes, not of a few.

## Step: Are these the numbers of the course?

All 87 agree. Signs are not compared.

## Exercises

1. How much would the first component explain without scaling?
2. Which variable would then weigh most in it?
3. What do the variances of all five scaled components add up to?

## Common mistakes

- **Comparing signs between programs.** They are arbitrary.
- **Keeping two components because a page has two dimensions.** Look at how much they explain.
- **Taking a group in the picture for a finding.** It may be the day of the measurement.
