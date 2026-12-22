# What can data say before any test?

**The question.** A trial of 530 babies, 431 clutches of frog eggs, a funding
dispute, a cancer diagnosis: each comes as a table of rows and columns. What can you learn from
such a table with averages, proportions and plots, before any statistical test?

**Why it matters.** Most mistakes in an analysis happen before the test: a skewed variable
summed up by its mean, a comparison that hides a third variable, a column of numbers stored as
text. Looking first catches them.

**The goal.** Follow the first chapter of OpenIntro's biostatistics book: measure the centre and
spread of a variable, see its shape, compare two variables, and then answer three real questions.

## What you will learn

- How rows, columns and the types of variables make a data matrix.
- When the median says more than the mean, and what a log transformation is for.
- How to read histograms, boxplots, scatterplots and segmented bar plots.
- What a relative risk is, and when it must not be computed.
- How a third variable can turn a comparison around (Simpson's paradox).
- How a few genes can vote on which leukemia a patient has.

## Data

| File | What it holds |
|---|---|
| `LEAP.rda` | 530 children at high risk of peanut allergy: the group each was assigned to and the result of the oral food challenge (OFC) at age five |
| `frog.rda` | 431 egg clutches of a frog on the Tibetan Plateau: altitude, egg and clutch size, clutch volume, and the mother's size where known |
| `famuss.rda` | 595 people who trained one arm for 12 weeks: change in strength, height, weight, race and ACTN3 genotype |
| `nhanes.samp.adult.500.rda` | 500 US adults of the NHANES survey |
| `wdi.2011.rda` | 165 countries in 2011: income per person, life expectancy and more |
| `dds.discr.rda` | 1,000 people supported by California's Department of Developmental Services |
| `golub.small.rda`, `golub.train.rda`, `golub.test.rda` | Gene expression of leukemia patients: 10 genes of 10 patients, and 7,129 genes of 62 patients and of 10 more |
| `arenosa.rda` | Transcripts of 1,088 cold-responsive genes in two populations of a rock cress, with and without weeks of cold |

These are R data files; `read_rdata()` gives the tables inside one by name.

## Where data come from

How data were collected decides what they can say. A **sample** stands for a population only if
its members were picked at random; asking whoever is at hand (a convenience sample), or hearing
only from those who answer, tilts it. A **stratified** sample draws from every group, a
**cluster** sample takes some groups whole, and a **multistage** sample draws again within them.

In an **experiment** the researchers assign the treatment, best at random, so the groups differ
only by it and by chance. In an **observational study** they only watch, and a **confounder**, a
variable tied to both the exposure and the outcome, can make two things look linked. LEAP is an
experiment; the frogs and the funding below are observations.

## Step: Did eating peanuts early prevent the allergy?

LEAP assigned babies at high risk either to avoid peanuts or to eat them, until age five. Of the
263 who avoided them, 36 failed the food challenge (13.7%); of the 267 who ate them, 5 did
(1.9%). The difference is 11.8 percentage points, and the **relative risk**, the ratio of the two
proportions, is 7.31: avoiding peanuts went with seven times the risk.

A relative risk needs proportions that estimate the risk in each group. If a study had picked
its participants by their outcome, so many with the allergy and so many without, the share who
have it would be the researchers' choice, and the ratio would mean nothing.

## Step: Look at a data matrix.

Each row is a case, here one clutch of eggs, and each column a variable. Clutch volume is
**continuous**; a count is **discrete**; genotype is **nominal**, a category without an order;
an age cohort is **ordinal**. The mother's size is missing for 302 of the 431 clutches, so any
result about it rests on 129.

## Step: Measure the centre and the spread.

The mean clutch volume is 882.5 mm³ and the median, the middle value, 831.8. The **standard
deviation** (379.1) is the typical distance from the mean; the **interquartile range** (IQR,
486.9) is the width of the middle half of the data.

Leaving out the four largest clutches does not move the median and moves the IQR by 7, but it
takes 15 off the mean and 30 off the standard deviation. The median and IQR are **robust**: a few
extreme values hardly change them.

## Step: See the shape of a distribution.

A histogram counts the values in bins: 4 clutches up to 200 mm³, 29 up to 400, 69 up to 600.
As R does, a value on an edge counts in the bin below it. The tail to the right makes the
distribution **right-skewed**. A distribution with one peak is unimodal; with two, bimodal.

A boxplot draws the quartiles as a box with the median inside. The whiskers end at the last
values within 1.5 IQR of the box, here at most 1826.8, and each value beyond them is drawn on its
own: 10 large clutches and no small ones. The heights of the 595 people are nearly symmetric.

## Step: Transform skewed data.

Most of the 165 countries earn less than $20,000 per person, and a few far more, so the first
histogram is one tall bar and a long tail. The logarithm spreads the low incomes out.

For a symmetric, bell-shaped variable about 70% of the values lie within one standard deviation
of the mean and 95% within two (the **empirical rule**). Log income has mean 8.50 and SD 1.54, so
the rule puts 70% of countries between about $1,061 and $22,893. The count is 60%, and 99% lie
within two: the log took away the skew, but the shape is flatter than a bell. A rule about a
shape is worth checking against the data.

## Step: Summarize a categorical variable.

A category has counts and proportions rather than a mean. ACTN3 makes a protein of fast muscle
fibres, and people carry CC, CT or TT at its site r577x. CT is the most common here (261 people,
43.9%). The two bar plots differ only in their scale.

## Step: Compare two numerical variables.

Larger mothers lay larger clutches: the points rise together, a **positive association**.
Taller adults weigh more, while BMI, made to take height out of weight, hardly changes with
height.

The **correlation** *r* runs from -1 to 1 and measures how close the points lie to a line: 0.68
for the frogs, 0.41 for height and weight, -0.08 for height and BMI. It suits only straight
relationships. Life expectancy climbs steeply with income and then levels off, so the logs of
both are correlated instead. The book prints 0.79 for these; its data give 0.77 in all three
languages.

## Step: Compare two categorical variables.

A **contingency table** counts each pair of categories. Its row proportions answer one question
(what share of the African American participants carry CC? 59.3%) and its column proportions
another (what share of the CC carriers are African American? 9.2%). A segmented bar plot draws the
table, and with `position: "fill"` every bar has the same height, so the shares can be compared
although 467 of the 595 people are Caucasian.

## Step: Compare a number across groups.

Side-by-side boxplots compare a number between categories. The median change in strength is 42.9%
for CC, 45.5% for CT and 50.0% for TT, a small step beside the spread within each genotype. The
book draws hollow histograms for the same comparison; here density curves, smoothed histograms,
do that job.

Clutches found higher up tend to be larger, though not at every site. The altitudes in the file
are text with a comma, such as `3,462.00`. Sorted as text they would come out right here only
because all have four digits, so the code turns them into numbers first.

## Step: Case study: were disability funds shared unfairly?

California supports people with developmental disabilities. In a sample of 1,000 of them the mean
yearly amount was $11,066 for Hispanic consumers and $24,698 for White non-Hispanic ones, and an
allegation of discrimination followed.

Look at the other variables before the conclusion. Spending rises steeply with age, because
adults away from their parents need more support. And the groups differ in age: 238 of the 376
Hispanic consumers are under 18, against 133 of the 401 White ones. Age is a confounder.

Within each age cohort the gap nearly vanishes, and in five of the six the mean is higher for
Hispanic consumers. This is **Simpson's paradox**: a difference seen in the whole disappears or
turns around within the groups. It does not prove the system fair; it shows that this gap comes
from age.

## Step: Case study: which leukemia does a patient have?

Two leukemias, AML and ALL, need different treatment. In 1999 Golub and others asked whether gene
expression alone can tell them apart. For each gene, take the mean in AML patients less the mean
in ALL patients; the genes with the most extreme differences are the most telling.

Ten genes of ten patients show the idea: gene A stands out at 9,083, and C at -3,310. With all
7,129 genes and 62 patients most differences lie near zero, and 1,261 are outliers.

The five largest and the five smallest differences then vote on ten patients who were kept aside.
Each gene votes for the leukemia whose mean is nearer the patient's value, with a weight: the
distance from the midpoint of the two means. Patient 1 gets 98,530 for AML and 25,863 for ALL. All
ten are predicted correctly. Ten patients are few, and the published method also weighs how well
each gene separates the two. (In the book's sum for ALL, 5,571 is a slip for 5,751; its total is
right.)

## Step: Case study: which plant answers the cold more strongly?

*Arabidopsis arenosa* grows on shaded rock at Kasparstein in Austria (KA), where it needs winter
to flower, and on railway tracks at Triberg in Germany (TBG), where it does not. Three plants of
each were kept cold for weeks (V) and three were not (NV).

The mean transcripts of a gene are so skewed that only their logs show the boxes. To compare the
answers, take the ratio of cold to not cold on a log2 scale: 1 is twice as much, -1 half. The
median ratio is 0.92 in KA and 0.33 in TBG, and KA's box is wider, so its genes answer more
strongly in both directions. One gene has no transcripts in KA without cold, so its ratio is
infinite and it is left out.

## Step: Save the results.

The clutch measures, the correlations, the genotypes by race, the spending by age, the leukemia
votes and the answers to the cold.

## Common mistakes

- **Giving only the mean of skewed data.** For incomes, volumes and transcripts the median and IQR
  describe the typical case better.
- **Correlating a curve.** *r* measures closeness to a line; plot the points first.
- **Comparing averages of groups that differ in something else.** Split by the variable that
  could explain the gap, as age does here.
- **Reading counts where shares are meant.** The Caucasian bar is tallest because more Caucasian
  people were studied, not because of their genes.

## Your own data

1. Read the table, and check its rows, its columns and what is missing.
2. Plot each variable on its own: a histogram for numbers, bars for categories.
3. Plot the outcome against each other variable, then those variables against one another.

## Exercises

1. How much larger is the mean than the median clutch size (the number of eggs) of the frogs?
2. What would the White not Hispanic consumers cost on average if their ages were spread as the Hispanic consumers' are?
3. How many genes does the cold raise at least four times in KA, but less than twice in TBG?
