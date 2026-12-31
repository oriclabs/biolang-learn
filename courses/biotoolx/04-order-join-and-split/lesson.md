# Order, join and split

**The question.** Files of aligned reads come in the wrong order, one per lane, or with the wrong
sample name. How do you put that right without aligning again?

**Why it matters.** Most programs demand reads sorted by position, and variant callers go by the
sample name in the header, not by the name of the file. A wrong name there mixes up patients.

**The goal.** Sort in the two useful orders, join two samples and take them apart again, index the
result, correct a sample name, and go back to unaligned reads.

## What you will learn

- When reads must be sorted by position, and when by name.
- What a read group is, and how it keeps samples apart within one file.
- How to change a header without touching the reads.

## Data

Small public test files of the nf-core project, made from real reads.

| File | What it holds |
|---|---|
| `virus-unsorted.bam` | reads of a SARS-CoV-2 sample, as the aligner wrote them |
| `human1.bam`, `human2.bam` | reads of two samples on a part of chromosome 22 |

## Step: Why does the order matter?

An aligner writes reads in the order in which they were sequenced. Sorted by position, all reads of
one place are next to each other, so a program can go along the genome with little memory, and an
index becomes possible.

## Step: How do the two reads of a pair come together?

Some steps need both reads of a pair at once. `sort -n` orders by name; `collate` only brings equal
names together, which is quicker and enough for most uses. The order of the names in `collate` is not
fixed, so the comparison below sorts its lines first. Two names have three lines: these reads have
two places on the genome.

## Step: How are two samples put into one file?

`merge` keeps the reads in order and joins the headers. `cat` puts one file behind the other without
unpacking them: very quick, but the result is no longer sorted.

## Step: And how are they taken apart again?

Each read carries the name of its read group (`RG:Z:1`). `split` writes one file for each group and
needs no other information. This only works if the groups were named when the reads were aligned.

## Step: How is a file indexed?

The index lies beside the file as `.bai` and holds where in the file each part of the genome starts.
Fetching a region then takes the same short time from a small file and from a very large one.

## Step: How is the name of a sample put right?

`addreplacerg` gives every read a new group. If only the header is wrong, `reheader` changes it and
copies the reads as they are, which is much quicker. Look at the result with `samples`.

## Step: How do I get back to the reads as they were sequenced?

`reset` removes everything the aligner added and turns reads of the reverse strand round again. The
extra lines of reads with two places go too, so 5,642 of the 5,644 lines are left. The result can be
aligned anew, for example to a newer genome.
