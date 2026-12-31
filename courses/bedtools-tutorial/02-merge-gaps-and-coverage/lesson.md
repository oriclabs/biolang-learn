# Merging, gaps and coverage

**The question.** RefSeq lists 459,752 exons, and many lie on each other, as one gene has several
transcripts. How much of the genome do they cover together, where are the gaps, and how deep are
the exons piled up?

**Why it matters.** Counting each exon by itself would count the same bases many times. Merging
first gives the bases that are covered at all. The same steps say which part of an exome a
sequencing run missed, or how evenly the reads of a genome are spread.

**The goal.** Merge the exons, find what they leave free, count the depth at every base, and join
the steps to answer a question no single command answers.

## What you will learn

- How to merge intervals that touch, or that lie close together, and keep what went into them.
- Why the gaps need the lengths of the chromosomes.
- How to read a table of depths, and what a bedGraph file is.
- How to chain commands, so that the answer of one is the question of the next.

## Data

The files of the tutorial, for the human genome hg19.

| File | What it holds |
|---|---|
| `exons.bed` | 459,752 exons of RefSeq genes, one line for each transcript, sorted |
| `genome.txt` | the length of each of the 93 chromosomes and contigs |
| `cpg.bed` | 28,691 CpG islands |
| `gwas.bed`, `hesc.chromHmm.bed` | SNPs and chromatin states, for the exercises |

## Step: Which stretches do the exons cover?

The 459,752 exons make 229,241 stretches, which cover 74,754,313 bases. The file must be sorted by
chromosome and start: a program that reads from start to end then needs to remember only the
stretch it is in.

## Step: How many exons went into each stretch?

`-c 1 -o count` adds a count: `-c` names the column, `-o` what to do with it. 103,379 of the
stretches hold more than one exon.

## Step: What if stretches close together count as one?

`-d 1000` also joins stretches with up to 1,000 bases between them. That leaves 142,468. The first
one joins 12 exons at the start of chromosome 1.

## Step: Which exons were merged?

`-o collapse` lists the values of a column, here the names. Two columns with two operations go in
one command: `-c 1,4 -o count,collapse`.

## Step: Which parts of the genome hold no exon?

The gaps are what the exons leave free: 3,062,406,951 bases. The first gap starts at 0 and the last
ends where the chromosome ends, which is why the command needs the lengths in `genome.txt`.

## Step: How much of the genome is covered once, twice or more?

`genomecov` counts the depth at each base and gives a table for each chromosome and for the whole
genome: depth, bases with that depth, size, share. 97.6% of the genome holds no exon, and 1.4%
exactly one. The table is the one the tutorial prints. The original program needs a few minutes for
this step, as the tutorial says too.

## Step: Where is the genome covered, and how deep?

`-bg` gives the places instead of the totals, as bedGraph: one line for each run of bases with the
same depth. There are 245,860.

## Step: Which CpG islands lie where at least ten exons do?

Every command can read what the one before wrote, with `-` for the file. Here `awk` keeps the runs
with a depth of ten or more, `merge` joins them, and `intersect -u` writes each island that meets
one, once. 98 islands do.
