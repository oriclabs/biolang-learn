# Look into a BAM file

**The question.** Somebody gives you a BAM file. What is in it, is it whole, and how do you see the
reads you care about?

**Why it matters.** BAM files are packed, so a text editor shows nothing. A handful of commands
answers most questions in seconds, also for a file of a hundred gigabytes.

**The goal.** Go from the header to single reads, count them, pick some, and look at one place of the
genome.

## What you will learn

- What the header, the flags and the columns of a read say.
- How to see whether a file was cut off while it was copied.
- How to choose reads by quality, by flag, by place or by an expression.

## Data

Small public test files of the nf-core project, made from real reads.

| File | What it holds |
|---|---|
| `human1.bam`, `human2.bam` | reads of two samples on a part of chromosome 22 |
| `HG00349.bam` | reads of one person of the 1000 Genomes Project, 100,000 bases of chromosome 20 |
| `virus.bam` | reads of a SARS-CoV-2 sample |
| `chr22.fa` | the part of chromosome 22, 40,001 bases |

## Step: What does the file say about itself?

The header names the genome's sequences and their lengths (`@SQ`), the samples (`@RG`) and the
programs that made the file (`@PG`). `samtools samples` lists the sample of each of many files.

## Step: What does one read look like?

One line for each read: name, flag, sequence, position, how sure the place is, and the CIGAR, which
says how the read lies there. `130M13S` means 130 bases that lie on the genome and 13 at the end that
do not.

## Step: What does the number in the second column mean?

The flag is a sum of yes-or-no answers. 99 says: paired, both reads as expected, the mate on the
reverse strand, first read of the pair. 1024 marks a copy of another read.

## Step: Is the file whole?

`quickcheck` looks at the start and the end only. A BAM file ends with a fixed mark, which is missing
if a copy or a download stopped early. The last file here was cut on purpose.

## Step: How many reads are mapped, and where?

`flagstat` counts by flag: 5,642 of the 5,644 lines are mapped, and 2 are extra places of reads that
are there already. `idxstats` gives the reads of each sequence from the index, without reading the
file.

## Step: Which reads do I want to see?

`-q 30` keeps reads whose place is sure, and `-F 0x904` leaves out those that are not mapped or not
the main line of a read: 5,640 stay. `-e` takes an expression, here reads of at least 100 bases
without a difference from the genome. A region needs an index and gives the reads that touch it.

## Step: How do the reads lie on the genome?

`tview` draws the place as text: a dot or comma is the genome's base on the forward or reverse
strand, and a letter is another one. Without `-d T` it opens a view you can move around in.
