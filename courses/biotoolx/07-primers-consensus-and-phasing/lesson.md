# Primers, consensus and phasing

**The question.** Some experiments need more than counting: which bases come from a primer and not
from the patient, what is the sequence of this patient's virus, and which variants lie together?

**Why it matters.** A primer always shows the sequence it was made with. If it stays in the reads, it
hides a real variant below it.

**The goal.** Clip primers, look at the amplicons, write the virus' own sequence, and use the smaller
commands of SAMtools for phasing, targets and genomes with gaps.

## What you will learn

- Why primers are clipped by position and not by sequence.
- What an N in a consensus sequence says.
- What phased means.

## Data

Small public test files of the nf-core project, made from real reads.

| File | What it holds |
|---|---|
| `virus.bam`, `virus.fa` | reads of a SARS-CoV-2 sample and the genome they were aligned to |
| `primers.bed` | where the primers of a published scheme lie |
| `human1.bam` | reads of a sample on a part of chromosome 22 |
| `HG00349.bam` | reads of one person of the 1000 Genomes Project |

## Step: Which part of a read is primer?

The primers are given as places in a BED file. That file names the genome `MN908947.3` and the reads
name it `MT192765.1`, so the name is changed first: names that do not fit are a common reason why
nothing is clipped. In 50 of the 200 reads a part is primer.

## Step: How well is each amplicon covered?

`ampliconstats` counts the reads of each of the 98 stretches between two primers. In a real run, look
for amplicons with no reads: a mutation below a primer can stop it from working.

## Step: Which sequence did the patient's virus have?

`consensus` writes the base most reads agree on, and N where there are none. Most of this sequence is
N, as 200 reads are far too few for a genome of 29,829 bases. Check the Ns before comparing two
viruses.

## Step: Which genome does a file need?

With the `MD` tags that `calmd` writes, the genome can be rebuilt from the reads alone. `reference`
does that, again with N where no read lies. This helps when a file came without its genome.

## Step: Which letters lie on the same copy of a chromosome?

If one read shows two variants, both are on the same copy of the chromosome. `phase` joins such reads
into sets; the first one starts at position 2,123.

## Step: Which stretches did a targeted experiment reach?

`targetcut` looks for stretches with reads between long parts without any. The file holds 100,000
bases of chromosome 20, and they are found as one stretch. It was written for experiments with fosmid
pools and is rarely needed today.

## Step: What if the genome was written with gaps?

An assembly can be written with `*` where some reads have extra bases. Positions then count the gaps
too. `depad` turns them into usual ones: the second read moves from 9 to 7. The two reads are made up
for this step, as such files are rare.
