# Factors and data frames

**The question.** Three samples of one E. coli population (Ara-3 of the long-term evolution
experiment) were sequenced and compared with their ancestor's genome. The calls sit in a table
of 801 rows and 29 columns. How do you read such a table, see what is in it, and take out the
rows, columns and single values you need?

**Why it matters.** Most analyses begin with a table someone else made: from a variant caller,
a sequencing centre or a spreadsheet of samples. Reading it, summing it up and cutting it into
pieces are the moves every later step needs.

**The goal.** Follow the course's second R episode step by step: read the table, sum up its
columns, count the bases the SNPs change to, pick values by row and column, change types, sort,
rename and save, then read the spreadsheet that describes the experiment's samples.

## What you will learn

- How to read a CSV file into a table and see its size and its columns' ranges.
- What R's factors do, and how to count a column's values in BioLang.
- How to pick single values, rows and columns, by position and by a test.
- How to turn text into numbers, sort rows, rename a column and save a table.
- How to read a sheet of an Excel workbook.

## Data

| File | What it holds |
|---|---|
| `combined_tidy_vcf.csv` | The course's 801 variant calls: `sample_id`, the position (`POS`), the reference and alternative bases (`REF`, `ALT`), the call's quality (`QUAL`), the read depth (`DP`) and 23 more columns |
| `Ecoli_metadata.xlsx` | The experiment's 30 samples: generation, clade, strain, citrate use (`cit`), sequencing run and genome size in Mb |

## Step: Read the table of variant calls.

The table has 801 rows and 29 columns. R's `summary()` gives each column's range; for the
position, the call quality and the read depth:

| Column | Smallest | Median | Mean | Largest |
|---|---|---|---|---|
| `POS` | 1,521 | 2,290,361 | 2,243,681.944 | 4,629,225 |
| `QUAL` | 4.385 | 195 | 172.276 | 228 |
| `DP` | 2 | 10 | 10.566 | 79 |

BioLang's `summary()` of a column gives the same numbers.

## Step: Keep four columns.

The course keeps the 1st to 3rd and the 6th column: `sample_id`, `CHROM`, `POS` and `ALT`. R
counts columns from 1, BioLang from 0, so they are columns 0, 1, 2 and 5 of `columns(variants)`.
The first ALTs are G, T, T, CTTTTTTTT, CCGCGC and T: single bases are SNPs, longer ones indels.

## Step: Count the bases the SNPs change to.

The course puts the one-letter ALTs together and makes them a **factor**: R's way of keeping a
column of categories with a fixed list of **levels**, A, C, G and T, in alphabetical order. Its
summary counts each level: 211 A, 139 C, 154 G and 203 T. BioLang has no separate factor type:
`unique()` and `sort()` give the levels, and counting the rows of each gives the same numbers.
R's `plot()` of a factor draws one bar for each level; BioLang's `plot()` with `type: "bar"`
draws the same bars from the counts. The colours only tell the bars apart; R draws them all
grey. Giving the levels in the order of their counts, C, G, T, A, puts the bars from the rarest
base to the commonest.

## Step: Pick values by row and column.

R's `variants[1, 1]` is the first row's `sample_id`, SRR2584863. `variants[2, 4]` is the `ID`
column, which is empty in every row: R shows `NA`, BioLang `nil`. The last cell,
`variants[801, 29]`, is T. The first ten rows' REF and ALT show what each variant changes, and
the 164 rows whose reference base is A start at positions 2,407,766, 2,446,984 and so on.
Sample SRR2584863 has 25 of the 801 rows.

## Step: Change a value's type.

`c(3, 11, 'X', 6)` in R is text, because one value is. Turning it into numbers gives 3, 11,
`NA` and 6: X is not a number. Positions given as text become numbers the same way. R's
`as.numeric()` of a factor gives each value's level number, counted from 1: the first SNPs
are all A, level 1.

## Step: Sort the rows.

The deepest call is covered by 79 reads. Sorting by `DP` puts the shallowest calls first (six
of depth 2); `arrange(t, "-DP")` sorts downwards: 79, 46, 41, 29, 29, 27.

## Step: Rename a column and save.

`rename()` gives `sample_id` the name `strain`. The rows of SRR2584863 are saved as a CSV file,
with the position first so that each row has its own name.

## Step: Read the samples' spreadsheet.

`read_excel()` reads the workbook's first sheet: 30 samples and 7 columns. Citrate use (`cit`)
is `minus` in 9, `plus` in 9 and `unknown` in 12. R's `Ecoli_metadata[7, 7]` is the seventh
sample's genome size, 4.62 Mb, and the median genome size is 4.625 Mb. The course's exercise
renames `sample` to `sample_id`, adds the genome size in base pairs and saves the table.

## Common mistakes

- **Counting from 1.** R's `variants[2, 4]` is row 1, column 3 in BioLang.
- **Numbers read as text.** A column with one non-number in it is read as text; turn it into
  numbers before comparing or summing.
- **Sorting text that looks like numbers.** `"11"` comes before `"3"` as text. Sort numbers.
- **Treating `NA` as a value.** An empty cell is missing, not zero: `mean()` of a column with
  missing values needs them left out first.

## Your own data

1. Read your table with `read_csv()` (or `read_tsv()`, or `read_excel()` for a workbook).
2. Check `nrow()`, `ncol()` and `summary()` of the columns you need before going on.
3. Keep the rows and columns you need, sort them, and save the result with `write_csv()`.

## Exercises

1. How many samples in the spreadsheet have an unknown citrate use (cit)?
2. How many variants of SRR2584863 have a read depth (DP) of 10 or more and REF longer than one base?
