# Manipulating and analysing data: select, filter, group, pivot and join

**The question.** The course's table has one row for each of 1,474 mouse genes in each of 22
samples, from cerebellum and spinal cord, 0, 4 and 8 days after influenza infection
(Blackmore and others, 2017). Which samples were sequenced deepest? How does a gene's
expression change from day 0 to day 8? What do the genes do?

**Why it matters.** Most of an analysis is getting a table into the shape a question needs:
fewer columns, some rows, one number per group, samples as columns, descriptions joined on.
dplyr and tidyr name these steps, and every language has them.

**The goal.** Follow the course's dplyr episode step by step.

## What you will learn

- How to pick columns and rows, and chain the steps.
- How to add columns computed from others.
- How to summarise and count by group, and sort the result.
- How to pivot a table from long to wide and back, and what happens to missing values.
- How to join two tables on a shared column.

## Data

| File | What it holds |
|---|---|
| `rnaseq.csv` | 32,428 rows: 1,474 genes in 22 samples, with each sample's sex, infection, day and tissue and each gene's description |
| `annot1.csv` | Descriptions of the first ten genes of the table |
| `annot2.csv` | The same, with the gene column named `external_gene_name` |
| `annot3.csv` | Descriptions of ten of the genes and five mitochondrial genes the table does not have |

## Step: Read the table.

32,428 rows and 19 columns.

## Step: Pick columns.

`select()` keeps the columns named: gene, sample, tissue and expression leave 4. dplyr leaves
columns out with a minus, `select(rna, -tissue, -organism)`; BioLang has `drop_cols()`. 17
columns are left.

## Step: Pick rows.

`filter()` keeps the rows for which a test is true. 14,740 rows are from males, 4,422 from
males not infected. 4,290 rows have no human gene of the same origin (`NA` in R, `nil` here).

## Step: Join steps with pipes.

A pipe, `|>`, hands the table to the next step, so a filter and a select read in the order
they are done. Only 9 rows of females on day 0 are above 50,000 reads, from 3 genes: Plp1,
Atp1b1 and Glul.

## Step: Make new columns.

`mutate()` adds a column computed from others: day 8 is 192 hours or 11,520 minutes. The course
then takes the log of expression and keeps genes on the X or Y chromosome with a phenotype
described and log expression above 5: 649 rows. A gene with no reads has a log of minus
infinity, in R, Python and BioLang alike.

## Step: Summarise groups.

`group_by()` then `summarise()` turns each group of rows into one row. By gene there are 1,474
groups; by sample 22. Grouping by gene, infection and day gives 4,422 groups. BioLang's
`group_by()` takes one column, so for several columns a key made of their values does the
grouping. Dok3's mean falls from 169 on day 0 to 156.5 on day 4 and 61 on day 8.

## Step: Count.

`count()` gives the rows in each group: 22,110 rows of infected samples and 10,318 not
infected; by day, 11,792 on day 4 and 10,318 on each of days 0 and 8. Every sample has 1,474
rows. The course's challenge sums expression by sample: GSM2545350 is the deepest, 3,255,566
reads, and GSM2545342 the shallowest, 2,349,728. Most of the genes in GSM2545336 (1,321 of
1,474) code for proteins. Two genes are described as giving abnormal DNA methylation, Xist and
Zdbf2.

## Step: Pivot wider.

`pivot_wider()` turns the values of one column into columns: one row per gene, one column per
sample, 1,474 rows and 23 columns. Where a gene has no value for a sample, the cell is missing,
unless a fill value is given: the course's three genes in three samples have 2 missing cells,
both for Cyp2d22, which `values_fill = 0` sets to 0.

## Step: Pivot longer.

`pivot_longer()` goes back: the 22 sample columns become a sample column and an expression
column, 32,428 rows again. Missing cells come back as rows with a missing value. The course's
challenge makes the mean expression of X and Y genes in females and males wide: genes on Y
average 3 reads in females and 2,117 in males.

## Step: Compare the times.

Mean expression by gene and day, made wide, gives a column for each day; dividing day 8 by day
0 and by day 4 gives two fold changes for each gene. Pivoting the two fold changes longer gives
2,948 rows, two per gene.

## Step: Join tables.

A full join keeps every row of both tables and matches them on a shared column. The first ten
rows of the table join to `annot1`'s descriptions on gene. `annot2` names that column
`external_gene_name`: dplyr matches them with `by = c("gene" = "external_gene_name")`; here the
column is renamed first. `annot3` has five mitochondrial genes the ten rows do not have, so the
join has 15 rows, those five with no sample or expression.

## Step: Save the table.

The wide table is saved as a CSV file.

## Common mistakes

- **Missing values in tests.** A test on a missing value is missing, not false: test for
  `nil` (`is.na()` in R) first.
- **Grouped order.** dplyr sorts groups by their values, as text for text columns; a table
  sorted another way before grouping comes out in the groups' order.
- **Joining on names that differ.** Two tables must share the column's name, or the join must
  be told which columns match.

## Your own data

1. Count the rows per sample to check every sample has every gene.
2. Sum expression by sample to see the depth of sequencing before comparing samples.
3. Make the table wide for a matrix of genes by samples, the shape most tools want.

## Exercises

1. Which gene has the highest mean expression on day 8?
2. In how many samples is Xist, a gene of the X chromosome, below 100 reads?
