# Design matrices: what each coefficient means

**The question.** A test for changed genes asks about one coefficient of a model, or a mix of
several. Which coefficients there are, and what each one means, is set by the design: a formula
such as `~ sex + time`, turned into a matrix with a column per coefficient and a row per sample.
How do you read a design, and how do you ask the question you mean?

**Why it matters.** The same data can be described by several designs. With an interaction or
without an intercept, a coefficient of the same name can mean something else, and a test of it
answers another question. Knowing what each group's fitted value is made of tells you which
coefficients, or which difference of them, to test.

**The goal.** Follow the course's "Extra exploration of design matrices" episode step by step,
with the samples of GSE96870 (Blackmore and others, 2017): cerebellum and spinal cord of female
and male mice, before and 4 and 8 days after influenza infection.

## What you will learn

- How a formula becomes the columns of a design, with and without an intercept.
- What each group's fitted value is made of, for one factor, two factors and their interaction.
- How to describe paired samples, and differences within and between mice.
- How to ask the same question by naming levels, by weights, or by one coefficient, and check
  that the answers agree.

## Data

| File | What it holds |
|---|---|
| `GSE96870_coldata_all.csv` | The 45 samples of both tissues: sex, day, infection, tissue and mouse |
| `GSE96870_counts_cerebellum.csv` | Reads counted for 41,786 genes in the 22 cerebellum samples |
| `GSE96870_coldata_cerebellum.csv` | The 22 cerebellum samples |
| `GSE96870_rowranges.tsv` | The genes |

## Step: Read the sample table.

45 samples. Day 0 samples are not infected (15); day 4 and day 8 samples are (16 and 14). All
mice were 8 weeks old. The pictures count the samples of each day and sex in each tissue: most
groups have 4, a few 3.

## Step: Compare males and females.

The 8 uninfected spinal cord samples. With `~ sex`, the design has an intercept and `sexMale`.
The females' fitted value is the intercept; the males' is the intercept plus `sexMale`. So
`sexMale` is the difference of males from females, and testing it compares the sexes.

## Step: Leave out the intercept.

With `~ 0 + sex`, each sex has a coefficient of its own, `sexFemale` and `sexMale`. Now the
difference of the sexes is `sexMale` minus `sexFemale`.

## Step: Compare the days.

The 12 male spinal cord samples. With `~ time`, day 0 is the intercept, and `timeDay4` and
`timeDay8` are the differences of day 4 and day 8 from day 0.

## Step: Two factors.

The 15 uninfected samples. With `~ sex + tissue`, the male spinal cord's fitted value is the
intercept plus `sexMale` plus `tissueSpinalcord`: the difference of the tissues is taken to be
the same in both sexes.

## Step: Two factors and their interaction.

With `~ sex * tissue`, the male spinal cord gets one more coefficient,
`sexMale:tissueSpinalcord`: how much the tissue difference differs in males. Testing it asks
whether the tissues differ differently in the two sexes.

## Step: One factor of the combinations.

The same four groups, as one factor `sex_tissue` with no intercept: each group has its own
coefficient, and every question is a difference of them.

## Step: Paired samples.

The 8 uninfected female samples come from 4 mice, each with both tissues. With
`~ mouse + tissue`, each mouse has its own level, and `tissueSpinalcord` is the tissue
difference within the same mouse. The mouse number is a category: BioLang writes
`factor(mouse)` in the formula and names the columns `mouse8` and so on, as R does.

## Step: Compare within and between mice.

Females at day 0 and day 4: a coefficient per mouse, and two columns built by hand, the spinal
cord's difference from the cerebellum at day 0 (`Spc.Day0`) and at day 4 (`Spc.Day4`). Their
difference compares the days within mice, though the mice of the two days are not the same.

## Step: Read the counts.

The 22 cerebellum samples, and the 27,430 genes with more than 5 reads over all of them, as in
the earlier lessons.

## Step: Fit sex and day.

DESeq2 names the coefficients its own way: `Intercept`, `sex_Male_vs_Female`,
`time_Day4_vs_Day0`, `time_Day8_vs_Day0`. Day 8 against day 0, asked by naming the levels or by
the weights 0, 0, 0, 1, finds the same 4,472 genes up and 4,282 down.

## Step: Fit sex, day and their interaction.

With `~ sex * time`, day 8 against day 0 is the change in the females only (the reference sex),
and `sexMale:timeDay8` is how much more or less it is in the males.

## Step: Fit one factor of sex and day.

Six groups, each with its own coefficient. The females' day 8 against day 0 is the difference of
two of them; the interaction is the weights 1, 0, -1, -1, 0, 1: (male day 8 minus male day 0)
minus (female day 8 minus female day 0).

## Step: Compare the answers.

Both ways find the same 2,969 genes up and 3,218 down in the females, and no genes whose change
differs between the sexes. The p-values of the two designs lie on the diagonal.

## Step: Save the results.

The genes found by each test, what each group's fitted value is made of, and the samples of each
combination are saved as CSV files.

## Common mistakes

- **Reading a coefficient's name as its meaning.** `timeDay8` is the change of day 8 in all
  samples with `~ sex + time`, but only in the females with `~ sex * time`.
- **Numbers as numbers.** A mouse number is a label. Used as a number in a formula it becomes
  one slope, not a level per mouse.
- **Weights in the wrong order.** A weight vector follows the order of the design's columns.
  Print them before you write the weights.

## Your own data

1. Write the question as a difference of groups first, then choose the design.
2. Print the design's columns and each group's fitted value before fitting.
3. Check a contrast two ways (by levels and by weights) when the design is unusual.

## Exercises

1. How many columns has the design `~ tissue * time` for all 45 samples?
2. With `~ sex + time` on the cerebellum, how many genes change between day 4 and day 0
   (adjusted p below 0.1, up and down together)?
