# How deep, how even

**The question.** Is there enough data at every place that matters, and is it spread evenly?

**Why it matters.** A variant can only be found where reads lie. "No variant found" means nothing at
a place without reads, so depth comes before any conclusion.

**The goal.** Get a summary of a file, the depth of each base, the share of the genome that is
covered, and a table of several people side by side.

## What you will learn

- Which few lines of `samtools stats` to look at first.
- The difference between depth and coverage.
- How to read a pileup line.

## Data

Small public test files of the nf-core project, made from real reads.

| File | What it holds |
|---|---|
| `HG00349.bam`, `HG00350.bam`, `HG00351.bam`, `HG00358.bam` | four people of the 1000 Genomes Project, 100,000 bases of chromosome 20 |
| `human1.bam`, `human2.bam`, `human1.cram` | two samples on a part of chromosome 22 |
| `chr22.fa` | that part of the genome |

## Step: What does a summary say?

`stats` writes many sections; the lines with `SN` are the summary. Of the 9,595 reads of this person,
9,557 are mapped and 101 are marked as copies.

## Step: How deep is each base?

`depth` prints one line for each base. `-a` also prints those with depth 0, without which a mean comes
out too high. The mean here is 9.5: enough to see most variants, but too little to be sure whether
each is on one or both chromosomes.

## Step: How evenly is the genome covered?

`coverage` sums up each sequence. Only 3.3% of this part of chromosome 22 has any read, but these
places are deep. That is what a targeted experiment looks like, and the drawn histogram shows it at
once.

## Step: How many reads of each person lie on each part?

`bedcov` adds up the depth over each part of a BED file, one column for each file. A part that is low
in one person only can be a deletion; one that is low in all of them is hard to sequence.

## Step: Which bases do the reads show at one place?

In `mpileup` output, a dot or comma is the genome's base on the forward or reverse strand, a letter
is another base, and `^` marks where a read starts. Variant callers begin with this view.
`mpileup` leaves out uncertain bases and counts a base only once where the two reads of a pair overlap;
BioLang's `pileup` counts them all, so its depths are higher.

## Step: What takes the room in a CRAM file?

CRAM stores only differences from the genome. `cram-size` lists what is left: 60% of this file are the
quality scores (`QS`).
