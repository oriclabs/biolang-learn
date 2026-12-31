# Genes, reads and variants on one map

**The question.** You have places on the genome: genes, reads, variants. Which belong together, and
what lies near what?

**Why it matters.** Most results of sequencing are places. They only mean something next to other
places: in which gene, how near to its start, covered by how many reads.

**The goal.** Answer nine such questions for a small part of chromosome 22 with one command each.

## What you will learn

- How to find what is nearest, near or covered.
- How to sum up values over intervals.
- Why strands matter for "before" and "after" a gene.

## Data

Small public test files of the nf-core project.

| File | What it holds |
|---|---|
| `chr22.gtf` | genes of a part of chromosome 22 |
| `gnomad.vcf.gz` | variants of that part |
| `human1.bam`, `human2.bam` | reads of two samples |

## Step: Which gene is nearest?

GTF and VCF count from 1 and BED counts from 0, so 1 is taken from each start. `closest -d` gives the
nearest gene of each variant and the distance: 0 means inside, and 2,509 of the 3,322 variants are.

## Step: What lies within 500 bases?

`window` also counts what is near but does not touch. Here it is 189 variants for the first gene.

## Step: How much of each gene do the reads cover?

`coverage` adds four columns: the number of reads, the bases with a read, the length, and the share.
802 reads lie on the first gene, yet they cover only 178 of its 2,611 bases.

## Step: What is the mean quality of the variants in each gene?

`map` takes a column of one file and sums it up over the intervals of another: count, mean, median,
minimum and more. Both files must be sorted.

## Step: Which part of the genes is not in an exon?

`subtract` cuts pieces out. Genes minus exons are the introns.

## Step: What lies around a gene?

`slop` makes intervals wider, `flank` takes only what lies beside them, and `shift` moves them. With
`-s` the strand counts: the second gene is on the reverse strand, so the 1,000 bases before its start
lie at higher positions, from 10,681 on.

## Step: Which genes form a group?

`cluster` gives the same number to intervals that touch or are at most 1,000 bases apart. The nine
transcripts form three groups.

## Step: Where do several samples have reads?

`multiinter` tells for each stretch which files have it, and `unionbedg` puts their depths side by
side. That is the start of a comparison between samples.
