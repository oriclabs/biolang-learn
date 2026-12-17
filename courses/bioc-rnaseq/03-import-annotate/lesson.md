# Import and annotate: counts, samples and genes kept together

**The question.** Mice were infected with influenza A through the nose, and RNA from their
cerebellum was sequenced before and 4 and 8 days later (Blackmore and others, 2017). The reads
have been counted for every gene. The course hands you three files: the counts, a table of the
22 samples and a table of the 41,786 genes. How do you read them and keep them in step?

**Why it matters.** Every later step (quality checks, tests for changed genes, gene sets) works
on counts with their sample and gene information beside them. If the three fall out of step,
counts are paired with the wrong samples and no error says so. Bioconductor keeps them in one
`SummarizedExperiment`, which refuses parts that do not fit.

**The goal.** Follow the course's "Importing and annotating quantified data into R" episode
step by step.

## What you will learn

- How to read a count table, a sample table and a gene table.
- How to check that their samples and genes agree, and put them in the same order.
- How to keep the three together, and why mismatched parts are refused.
- How to name and order the samples by group, and take subsets.
- How to look a gene up by its Entrez ID.

## Data

| File | What it holds |
|---|---|
| `GSE96870_counts_cerebellum.csv` | Reads counted for 41,786 genes (rows) in 22 samples (columns) |
| `GSE96870_coldata_cerebellum.csv` | The 22 samples: title, organism, age, sex, infection, strain, day, tissue and mouse |
| `GSE96870_rowranges.tsv` | The 41,786 genes: chromosome, start, end, strand, Entrez ID, product and kind (gbkey) |

## Step: Read the counts.

41,786 genes in 22 samples.

## Step: Read the sample information.

22 samples, each with 10 columns of information.

## Step: Read the gene information.

41,786 genes, each with where it lies, its Entrez ID, its product and its kind. Most are
mRNA (21,198) or non-coding RNA (12,285); the rest are exons, tRNAs, rRNAs, immune gene
segments and others.

## Step: Check that the names match.

The samples of the counts are the samples of the sample table, in the same order, and the
genes of the counts are the genes of the gene table. If they were not, `match()` in R (here,
picking each sample's row in the counts' order) puts the sample table in the counts' order.

## Step: Put them together.

`SummarizedExperiment()` keeps the counts, the gene table and the sample table as one. It
refuses a sample table of 3 rows for counts of 22 samples, and a gene table in another order.
BioLang keeps the three as one record, built by a function that makes the same two checks.

## Step: Look inside.

The first gene, Xkr4, has 1,891, 2,410 and 2,159 reads in the first three samples. Each sample
is named by sex, day and mouse (Female_Day0_9 and so on), and the samples are put in the
course's order of groups: females then males, day 0, day 4, day 8.

## Step: Answer the course's questions.

15 samples are infected and 7 not. For the first 500 genes, the mean count in the infected
samples has a median of 2.87 and a mean of 764; in the others, 3.14 and 771: most genes have
few reads, a few have very many. 4 samples are of infected females on day 8.

## Step: Keep the mRNA genes.

Keeping the genes whose kind is mRNA keeps 21,198 genes, in all 22 samples.

## Step: Look up genes.

`mapIds()` of the org.Mm.eg.db package gives the symbol of Entrez gene 497097: Xkr4. The
course's gene table has both, so it answers the same. For six human genes, the course asks the
hgu95av2.db package for their other names, and shows the first, the last or all of them when
there are several. BioLang asks NCBI Gene; its names are the same for five of the six, and for
gene 100008586 NCBI Gene now lists two names where the package lists eight.

## Step: Save the results.

The samples in order, with their labels and groups, and the number of genes of each kind are
saved as CSV files.

## Common mistakes

- **Trusting the order.** Two files written by different programs need not list the samples
  in the same order. Check, then match.
- **Entrez IDs as numbers.** An Entrez ID is a name, not a number: read it as text, as the
  course does with `colClasses`, so it is never rounded or reformatted.
- **One gene, many names.** Look-ups that return several names for one gene give only the
  first unless asked otherwise.

## Your own data

1. Read your counts and sample table, and check that their samples agree before anything else.
2. Name your samples by what they are (group and replicate), not by their sequencing IDs.
3. Keep the genes of the kind you study (here mRNA), and record how many you kept.

## Exercises

1. How many genes have no reads in any of the 22 samples?
2. How many of the genes are tRNA genes on chromosome 1?
