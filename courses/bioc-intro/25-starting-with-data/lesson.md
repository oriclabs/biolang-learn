# Starting with data: an RNA-seq table, factors, matrices and dates

**The question.** Mice were infected with influenza A through the nose, and the expression of
their genes in the cerebellum and spinal cord was measured by RNA-seq 0, 4 and 8 days later
(Blackmore and others, 2017). The course's table holds part of it: one row for each gene in
each sample. How do you read such a table and find your way around it?

**Why it matters.** Expression tables in this long form (one row per gene and sample) are what
many tools write and what plotting wants. Knowing how to look at one, and at the other shapes
data comes in (factors, matrices, dates, lists), is the start of any analysis.

**The goal.** Follow the course's "Starting with data" episode step by step.

## What you will learn

- How to read a CSV file and look at its size and columns.
- How to pick single values, rows and columns, and leave some out.
- What factors are, and how to set and rename their levels.
- How tables of mixed types, matrices, dates and lists behave.
- How to save a table.

## Data

| File | What it holds |
|---|---|
| `rnaseq.csv` | 32,428 rows: 1,474 genes in 22 samples. The gene, the sample, its expression (read count), organism, age, sex, infection, strain, day after infection (`time`), tissue, mouse, and eight columns describing the gene |

## Step: Read the table.

The table has 32,428 rows and 19 columns; the first genes are Asl, Apod, Cyp2d22, Klk6, Fcrls
and Slc2a4.

## Step: Look at its columns.

R's `str()` lists each column with its type and first values. The 19 columns run from `gene`,
`sample` and `expression` to `hsapiens_homolog_associated_gene_name`, the human gene of the same
origin. 1,474 genes were measured in each of 22 samples.

## Step: Pick rows and columns.

R's `rna[1, 1]` is the first gene, Asl, and `rna[1, 6]` its sample's sex, Female. R counts
from 1 and BioLang from 0, so R's `rna[1, 6]` is row 0, column 5. Row 200 is Stk17b in
GSM2545336, the last row Pbx1 in GSM2545380, and the middle row, R's `rna[n_rows / 2, ]`,
Pbx1 in GSM2545346. R takes row 16,214 there and drops the half of 16,214.5. Leaving out the
first column leaves 18; keeping the first six rows is `head()`. Those six rows are saved.

## Step: Make factors.

A factor holds categories with a fixed list of **levels**. For five mice, male, female, female,
male, female, the levels come in alphabetical order, female and male, unless they are given:
`factor(sex, levels = c("male", "female"))`. Plotting a factor draws one bar for each level, 2
males and 3 females. Renaming the levels to M and F changes the labels, not the counts. BioLang
has no separate factor type: a list of the levels, in the order you want, does the same work.

## Step: Mix types in a table.

The course builds a table whose columns mix numbers, text and true or false. R turns each such
column into text. Here the table is built with each column of one type: the temperatures are
given as text (`Str`), the kangaroo column as numbers (`Int`).

## Step: Make a matrix.

A matrix is a grid of numbers. R fills `matrix(1:9, ncol = 3)` column by column, so its rows
are 1 4 7, 2 5 8 and 3 6 9. BioLang's `matrix()` takes the rows. 3,000 random numbers make a
matrix of 1,000 rows and 3 columns.

## Step: Work with dates.

lubridate's `ymd()` reads year-month-day text as a date; BioLang's `date_parse()` does it with
a pattern, and `date_format()` writes the date back. The course puts ten dates together from
year, month and day columns: from 1985-05-24 to 2002-03-13, with a median of 1993-03-24, halfway
between the 5th and 6th. `dmy()`, day first, gives the same dates. `date_diff(b, a, "days")`
counts the days from a to b.

## Step: Keep different things in a list.

A list can hold values of any kind: the numbers 1 to 10, the 26 letters, a table and another
list. `l[[1]]` in R is `l[0]` in BioLang.

## Step: Save the table.

`write_csv()` saves a table as a CSV file, as R's `write.csv()` does.

## Common mistakes

- **Counting from 1.** R's `rna[1, 6]` is row 0, column 5 in BioLang.
- **Alphabetical levels.** A factor's levels are sorted unless you give their order: female
  comes before male, and bars and tests follow that order.
- **Dates as text.** `"2002-3-13"` sorts after `"2002-10-05"` as text; read dates as dates
  before comparing or sorting them.

## Your own data

1. Read your expression table and check its rows, columns and number of genes and samples.
2. Set the order of the categories you compare (control first, then treatment).
3. Read dates with the pattern they are written in, and compute days between them.

## Exercises

1. How many rows of the table are from female mice infected with influenza A?
2. How many days lie between 1985-05-24 and 2002-03-13?
