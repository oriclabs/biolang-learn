# Next steps: counts, samples and genes kept together

**The question.** An RNA-seq experiment is three tables that belong together: the counts (genes
by samples), what is known about each sample, and what is known about each gene. The course's
experiment has 1,474 mouse genes in 22 samples of cerebellum, 0, 4 and 8 days after influenza
infection (Blackmore and others, 2017). How do you keep the three in step, so that taking some
genes or samples takes them from all three?

**Why it matters.** When the counts and their descriptions are kept apart, a sort or a filter
on one and not the other silently pairs counts with the wrong samples. Bioconductor's
`SummarizedExperiment` keeps them in one object; DESeq2, edgeR and most other Bioconductor tools
start from it.

**The goal.** Follow the course's "Next steps" episode step by step.

## What you will learn

- What the three parts of an experiment are, and why their orders must agree.
- How to take a subset of genes and samples from all three parts at once.
- How to add information about the samples.
- How to work on the experiment as one long table, as tidySummarizedExperiment does.

## Data

| File | What it holds |
|---|---|
| `count_matrix.csv` | Counts of 1,474 genes (rows) in 22 samples (columns) |
| `sample_metadata.csv` | The 22 samples: organism, age, sex, infection, strain, day, tissue and mouse |
| `gene_metadata.csv` | The 1,474 genes: identifiers, product, chromosome, type, phenotype and human gene |
| `rnaseq.csv` | The same data as one long table, as in the earlier lessons |

The course made the first three from `rnaseq.csv`; they are in its repository.

## Step: Read the three tables.

The counts are a matrix of 1,474 genes by 22 samples: Asl has 1,170, 361 and 400 counts in the
first three samples. The sample table has 22 rows of 9 columns, the gene table 1,474 rows of 9.

## Step: Put them together.

The genes of the counts are the genes of the gene table, in the same order, and the samples
are the samples of the sample table: then gene i and sample j mean the same in all three. R
checks this with `stopifnot()` before building the `SummarizedExperiment`. BioLang keeps the
three as fields of one record, `{assay, col_data, row_data}`.

## Step: Take a subset.

`se[1:5, 1:3]` in R keeps the first five genes and the first three samples of all three parts
at once. Tests work as well as positions: the miRNA genes in the samples not infected are 7
genes in 7 samples. The first three genes in the samples of days 0 and 8 are 3 genes in 14
samples.

## Step: The same from the long table.

The course does the last subset from `rnaseq.csv` too. It asks for Asl, Apod and "Cyd2d22",
a typo for Cyp2d22, so it gets only Asl and Apod: 28 values. In the experiment, the genes are
kept by position, so no name can be mistyped.

## Step: Add sample information.

A new column of the sample table, here the centre that did the sequencing, is part of the
experiment from then on: 10 columns.

## Step: Work on it as one long table.

tidySummarizedExperiment shows the experiment as one row per gene and sample, 32,428 rows, with
the sample's information on each row, and lets dplyr's verbs work on it. Sample GSM2545336 has
1,474 rows; the female samples 17,688. The total counts per sample run from 2,349,728
(GSM2545342) to 3,255,566 (GSM2545350), as in the third lesson.

## Step: Draw the counts of each sample.

One density curve of counts + 1 per sample, on a log scale, coloured by infection: the curves
lie on top of each other, so the samples were sequenced alike.

## Common mistakes

- **Orders that do not agree.** Sorting the sample table but not the columns of the counts
  pairs counts with the wrong samples. Check both orders before putting them together.
- **Names typed by hand.** A mistyped gene name matches nothing and gives no error; check how
  many genes a filter kept.

## Your own data

1. Read your counts, sample table and gene table, and check that their orders agree.
2. Keep them together, and take subsets from all three at once.
3. Draw each sample's counts to see the samples look alike before testing for differences.

## Exercises

1. How many genes of the counts are protein coding and on the X chromosome?
2. How many samples are from female mice that were not infected?
