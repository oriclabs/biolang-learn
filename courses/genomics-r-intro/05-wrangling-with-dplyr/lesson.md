# Wrangling a table of variant calls

**The question.** The course's table holds 801 variant calls of three E. coli samples, with 29
columns. A question seldom needs all of it. How do you keep the columns and rows a question
needs, add what the table lacks, sum up each sample, and turn the table around when a
comparison needs one column for each sample?

**Why it matters.** dplyr's handful of verbs (select, filter, mutate, group and summarize,
pivot) cover most of the work between reading a table and plotting it. BioLang has the same
verbs, so an analysis reads the same in both.

**The goal.** Follow the course's dplyr and tidyr episode step by step on the variant table.

## What you will learn

- How to keep, drop and find columns by name.
- How to keep rows that pass one test or several.
- How to chain the steps with pipes, and take rows by their position.
- How to add a column computed from others.
- How to count rows and sum up groups.
- How to turn a long table wide and back.

## Data

| File | What it holds |
|---|---|
| `combined_tidy_vcf.csv` | The course's 801 variant calls: `sample_id`, `CHROM`, `POS`, `REF`, `ALT`, the call quality (`QUAL`), whether it is an indel (`INDEL`), the read depth (`DP`), the mapping quality (`MQ`) and 20 more columns |

## Step: Read the table.

801 rows and 29 columns. The course reads it with readr's `read_csv()` and looks at it with
`glimpse()`; BioLang's `read_csv()` reads it the same way, and `columns()` lists the 29 names.

## Step: Pick columns.

`select()` keeps the columns named: `sample_id`, `REF`, `ALT` and `DP`. Dropping `CHROM`
leaves 28. dplyr's `ends_with("B")` and `contains("i")` find columns by their names, and they
ignore case: the eight columns ending in B or b are VDB, RPB, MQB, BQB, MQSB, SGB, ICB and HOB.
`POS` and the columns with an i in their names, less `Indiv` and `FILTER`, are POS,
sample_id, ID, INDEL, IDV, IMF and ICB. In BioLang the same names come from testing each name
in `columns()`, upper- or lower-cased first.

## Step: Pick rows.

`filter()` keeps the rows whose test is true:

| Test | Rows |
|---|---|
| `sample_id == "SRR2584863"` | 25 |
| `REF` is T or G | 340 |
| an indel | 101 |
| `IDV` given (not missing) | 101 |
| `QUAL >= 100` | 666 |
| SRR2584863 and `QUAL >= 100` | 19 |
| SRR2584863 and (`MQ >= 50` or `QUAL >= 100`) | 23 |
| SNPs from 1 to 2 Mb with `QUAL > 200` | 77 |

## Step: Chain the steps with pipes.

dplyr's `%>%` and BioLang's `|>` both hand the result of one step to the next: keep the rows of
SRR2584863, then keep `REF`, `ALT` and `DP`. dplyr's `slice(1:6)` takes rows 1 to 6; BioLang's
`slice(t, 0, 6)` takes the same rows, counted from 0 with the end left out. The fifth to
eleventh deep calls (`DP >= 10`) of SRR2584863 lie at 1,733,343 to 3,401,754.

## Step: Add a column.

`mutate()` adds `POLPROB`, the chance that the site really varies, from the PHRED-scaled
`QUAL`: 1 − 10^(−QUAL/10). Most calls are near 1; the least sure, with a QUAL of 4.38, is 0.6356.

## Step: Count and sum up groups.

Counting the rows of each sample gives 25, 766 and 10; 700 calls are SNPs and 101 indels.
Grouping by sample and summing up the read depth:

| Sample | Mean | Median | Lowest | Highest |
|---|---|---|---|---|
| SRR2584863 | 10.40 | 10 | 2 | 20 |
| SRR2584866 | 10.59 | 10 | 2 | 79 |
| SRR2589044 | 9.30 | 9.5 | 3 | 16 |

## Step: Reshape the table between long and wide.

Grouping by sample and chromosome gives one mean depth for each pair: a long table. tidyr's
`pivot_wider()` makes each sample a column, so the chromosome's row holds the three means side
by side; `pivot_longer()` turns it back. All calls are on one chromosome, CP000819.1, so the
wide table has one row. BioLang's `group_by()` takes one column; to group by two, the course's
`group_by(sample_id, CHROM)` becomes a key made of both, `group_by(|v| f"{v.sample_id}
{v.CHROM}")`, and each group's rows give the two values back.

## Common mistakes

- **Forgetting that `contains()` ignores case.** `contains("i")` also finds `ICB` and `INDEL`.
- **Counting rows from 1 in `slice()`.** dplyr's `slice(1:6)` is `slice(t, 0, 6)` in BioLang.
- **Comparing with `NA`.** `IDV == NA` is never true; test for a missing value with `is.na()`
  in R and `== nil` in BioLang.

## Your own data

1. Keep the columns your question needs with `select()`.
2. Filter the calls on their quality and depth.
3. Group by sample, or by chromosome, and sum up; turn the result wide to compare samples.

## Exercises

1. How many SNPs (not indels) of SRR2584866 have a mapping quality (MQ) below 60?
2. What is the mean call quality (QUAL) of the indels of each sample, to one decimal, in the order of their names?
