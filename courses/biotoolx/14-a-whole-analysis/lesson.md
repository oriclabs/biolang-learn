# A whole analysis, checked against published numbers

**The question.** You download a file of aligned reads from a public archive. Is it the right one,
does your program count what the archive counted, and which parts of the genome does it cover?

**Why it matters.** A result is only worth as much as the files and programs behind it. Numbers that
somebody else published for the same file are the best test there is.

**The goal.** Check a file of the ENCODE project, compare ten counts with the published ones, keep the
reads whose place is sure, and find what they cover.

## What you will learn

- How to check a download with its checksum.
- How to test a program against published numbers.
- How single steps become one line that can be run again.

## Data

| File | What it holds |
|---|---|
| `encode.bam` | RNA-seq reads of K562 cells, ENCODE file ENCFF697RJZ, aligned to GRCh38 with STAR |

The published numbers are on [the page of the file](https://www.encodeproject.org/files/ENCFF697RJZ/).

## Step: Is this the file that was published?

ENCODE gives the MD5 sum `734aab1e39be72c0f9d0328ab580e873`, and the file has the same. On macOS the
command is `md5 -q`, in PowerShell `Get-FileHash -Algorithm MD5`.

## Step: Do the counts agree with the published ones?

All ten do:

| Count | Published | BioToolX | SAMtools |
|---|---|---|---|
| lines in total | 213,690 | 213,690 | 213,690 |
| duplicates | 0 | 0 | 0 |
| mapped | 39,046 | 39,046 | 39,046 |
| paired in sequencing | 210,102 | 210,102 | 210,102 |
| first of a pair | 105,051 | 105,051 | 105,051 |
| second of a pair | 105,051 | 105,051 | 105,051 |
| properly paired | 35,458 | 35,458 | 35,458 |
| both ends mapped | 35,458 | 35,458 | 35,458 |
| one end mapped | 0 | 0 | 0 |
| ends on different chromosomes | 0 | 0 | 0 |

Only 18% of the lines are mapped. That is low: usually most RNA reads find their place. Such a number
is a reason to look closer before using the data.

## Step: Which reads can be placed for sure?

`-F 0x904` leaves out reads that are not mapped or not the main line, and `-q 30` those that fit
several places. 33,518 are left.

## Step: On which chromosomes do they lie?

`idxstats` answers from the index. Chromosome 1 has the most reads. It is also the longest, but
chromosome 19 comes second although it is short: it holds very many genes.

## Step: Which stretches of the genome do they cover?

A read of RNA can span an intron. `-split` leaves the intron out, so only what was really read counts.
`merge` joins what overlaps and counts the pieces. The most covered stretches are in the
mitochondrion, whose genes are very active.

## Step: How does all of it run as one?

The four steps go into one line without files in between, and the result is the same in every byte.
Write such a line down with the version of the program, and anybody can repeat the analysis.
