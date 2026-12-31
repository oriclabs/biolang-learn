# From alignments to intervals and back

**The question.** Reads come as BAM, genes as BED, pairs as BEDPE. How do you go from one to the
other, and count reads for each gene?

**Why it matters.** A question about reads is often easier to answer with intervals. Each change of
format leaves something out, and it helps to know what.

**The goal.** Turn reads into intervals and back, take genes apart into exons, choose read pairs, and
make a table of counts.

## What you will learn

- What gets lost between BAM and BED.
- How a gene with several exons is written in one line.
- How to count reads of many samples at once.

## Data

Small public test files of the nf-core project.

| File | What it holds |
|---|---|
| `human1.bam`, `human2.bam` | reads of two samples on a part of chromosome 22 |
| `chr22.bed12` | nine genes with their exons, one line each |

## Step: How do alignments become intervals?

`bamtobed` keeps place, name, quality and strand; bases and base qualities are gone. With `-bedpe`, a
pair becomes one line with two places. For that the reads must be sorted by name.

## Step: And intervals alignments?

`bedtobam` makes a BAM file that a genome browser can show. With `-bed12`, the gaps between exons
become `N` in the CIGAR, as for a read of RNA that spans an intron. There are no bases, so the
sequence is `*`.

## Step: How do the reads get back into FASTQ files?

`bamtofastq` writes the reads as they were sequenced, one file for each end of the pair.

## Step: What are the parts of a gene with several exons?

A BED12 line holds the exons as two lists, sizes and starts. `bed12tobed6` gives each exon its own
line: 17 for nine genes.

## Step: Which pairs meet a gene?

`pairtobed` compares pairs with intervals; `-type both` wants both ends inside. `pairtopair` compares
two files of pairs. Only fifty pairs of the first sample are used there: so many reads lie at the same
places that every pair would meet almost a thousand others. `overlap` works out how many bases two
intervals of one line share.

## Step: How many reads of each sample lie on each gene?

`multicov` makes the table of counts, one column for each BAM file. `tag` writes the name of the gene
into each read, so that later steps can choose by it.

## Step: How do I look at the places?

`links` makes a web page with a link to the UCSC browser for each place, and `igv` writes a script
that takes a picture of each in the IGV browser.
