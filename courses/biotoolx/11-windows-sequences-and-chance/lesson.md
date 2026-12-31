# Windows, sequences and chance

**The question.** How do you cut a genome into windows, get the sequence below an interval, and tell
whether two sets of places meet more often than by chance?

**Why it matters.** Anything overlaps something. Before an overlap is called a finding, it has to be
compared with what random places would give.

**The goal.** Describe a region by windows, fetch sequences, sum up exons by gene, and set up a
comparison with chance that another person can repeat.

## What you will learn

- How to make windows and describe them.
- How to get sequences on the right strand.
- What a random set is good for, and why its seed is written down.

## Data

Small public test files of the nf-core project.

| File | What it holds |
|---|---|
| `chr22.fa` | a part of chromosome 22, 40,001 bases |
| `chr22.gtf` | its genes |
| `gnomad.vcf.gz` | its variants |

## Step: How many exons lie in each window?

`makewindows` cuts the region, `annotate -counts` counts, and `summary` describes a whole file: 20
exons with 454 bases on average.

## Step: How rich in G and C is each window?

`nuc` gives the shares of the letters. They go from 32% to 48% here. This matters because stretches
with very little or very much G and C give fewer reads.

## Step: What is the sequence of an exon?

`getfasta -s` turns the sequence round for genes of the reverse strand. `maskfasta` writes N over the
intervals, for example to keep an aligner away from repeats.

## Step: How many bases of exon does each gene have?

`groupby` works like a pivot table on lines that follow one another. The gene `ENSG00000287285`
appears twice, as another gene lies between its exons: sort by the name first if you want one line
for each. `expand` does the reverse and gives every value of a list its own line.

## Step: How far apart are the exons?

`spacing` adds the distance to the interval before. The first has none, and overlapping ones get -1.

## Step: Do two sets meet more often than by chance?

`fisher` counts overlaps and gives p-values, and `reldist` shows where between two intervals the
others lie. The p-value of 1 is no finding about these variants. The test estimates how many places
were possible from the sizes of the intervals, and in so short a region that estimate leaves no room.
Use it for whole chromosomes.

## Step: What does chance look like?

`shuffle` moves intervals to random places of the same length, `random` makes new ones, and `sample`
draws lines. With the same `-seed` you get the same places again, and BioToolX draws the same as
BEDTools. Repeat this many times to see how often chance gives your result.

## Step: How is work shared out?

`split` divides a file into parts, here with the same number of lines in each, to run them at the
same time.
