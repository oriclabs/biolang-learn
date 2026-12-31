# Are the numbers that came with a BAM file right?

**The question.** A project gives you a file of aligned reads, and a small table that says how many
reads and bases are in it. Do the reads give the same numbers?

**Why it matters.** These numbers are a receipt. If they agree, you have the right file, all of it, and your
programs count as the project did. If they do not, you find out now and not after a week of work.

**The goal.** Compute eight numbers from 3.2 million reads, and compare them with the table of the
1000 Genomes Project.

## What you will learn

- Which numbers describe a file of aligned reads.
- Which reads count as paired, properly paired and duplicate.
- Why "mapped bases" can mean three different numbers.
- What to do with a number that nearly agrees.

## Data

Reads of one woman, NA12878, that lie on chromosome 20 of the genome GRCh37. Every place was read about
five times. That is little, and was planned: the project preferred to read many people.

| File | What it holds |
|---|---|
| `reads.bam` | the aligned reads, 312 MB |
| `reads.bas` | the project's table, one line for each group of reads |

She is the same person as HG001 in the lesson on the
[Genome in a Bottle benchmark](../02-count-a-benchmark/).

## Step: What did the project write down?

The table has a line of names and a line of values. The names say exactly what was counted, for
example `#_mapped_reads_paired_in_sequencing`. That is worth copying for your own tables.

## Step: Do the reads give the same numbers?

`samtools stats` reads the file once and counts nearly everything. Two numbers need a command of their own.

| | Published | Here |
|---|---|---|
| Reads | 3,245,545 | 3,245,545 |
| Mapped reads | 3,227,627 | 3,227,627 |
| Mapped reads that come from pairs | 3,210,287 | 3,210,287 |
| Properly paired reads | 3,174,540 | 3,174,540 |
| Duplicate reads | 203,740 | 203,740 |
| Bases | 327,800,045 | 327,800,045 |
| Bases of duplicate reads | 20,577,740 | 20,577,740 |
| Mapped bases | 298,922,501 | 298,922,501 |

A read is **paired** if both ends of its piece of DNA were read. It is **properly paired** if both
ends also lie on the genome as expected: facing each other, at a sensible distance. **Duplicates**
are copies of one piece of DNA that arose in the laboratory. They do not count as separate evidence.

## Step: What is a mapped base?

Three answers, and all of them are reasonable:

| Meaning | Bases |
|---|---|
| All bases of the reads that were mapped | 325,990,327 |
| Only those that the aligner used, without ends that did not fit | 298,972,787 |
| Only those that lie on a base of the genome, so without insertions | 298,922,501 |

The project's number is the third. The first is 9 % larger than the others, and
50,286 inserted bases separate the second from the third. If your number is slightly
off, look for the definition before you look for a mistake.

## Step: How long were the pieces of DNA?

![Length of the pieces of DNA](pieces.svg)

The two ends of a pair show how long the piece between them was. Most pieces have about 400 bases.

This time the numbers only come close. Here half of the pieces have up to 387 bases, and the project says 388.
The mean is 379.5 here and 381 there. `samtools stats` leaves out the longest one percent, and
the project used a program of its own whose rules it does not give. So these two are not counted as confirmed.

## What did we learn?

- Compare a file with its table before you use it.
- Eight of eight counts agree exactly.
- Say what you counted. "Mapped bases" alone is not enough.
- A number that nearly agrees usually follows another rule. If the rule is not known, say that.
- The same check for files of the ENCODE project is on the
  [conformance page of BioToolX](https://biotoolx.biolang.dev/conformance.html#published).
