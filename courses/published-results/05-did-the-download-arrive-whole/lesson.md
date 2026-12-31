# Did the download arrive whole?

**The question.** You downloaded the reads of a published study. Is everything there, and is it what
the archive says?

**Why it matters.** A download that stops early often leaves a file that opens without a complaint.
The analysis then runs on half of the reads. Nothing looks wrong, and the result is.

**The goal.** Check two files against the size, the checksum, the number of reads and the number of
bases that the archive publishes for them.

## What you will learn

- Where an archive writes down what a file should be.
- What a checksum tells you, and what it does not.
- How to count reads and bases, and compare them with the archive.

## Data

Run DRR015090 of the European Nucleotide Archive: the genome of the mould *Aspergillus fumigatus*,
read on an Illumina MiSeq. Its spores are in the air everywhere, and can cause serious infections in people with weak defences.

| File | What it holds |
|---|---|
| `reads_1.fastq.gz`, `reads_2.fastq.gz` | both ends of each piece of DNA, 93 MB |
| `archive.tsv` | what the archive says about them |

## Step: What does the archive say?

The archive answers questions at an [address](https://www.ebi.ac.uk/ena/portal/api/) of its own.
Asked for this run, it returns a small table: the number of reads and bases, and the size and
the MD5 checksum of each file. For paired reads, `read_count` is the number of pairs.

## Step: Is every file complete?

A **checksum** is a short number that is computed from all bytes of a file. If one byte changes,
the checksum is another one. So two equal checksums mean, for all practical purposes, two equal files.

The size finds a download that stopped early. The checksum also finds bytes that changed, and files that were
swapped: the BioLang program compares the first file with the checksum of the second, and it does not fit.

A checksum does not say that the content makes sense. For that, the reads have to be looked at.

## Step: Do the reads add up?

| | Published | Here |
|---|---|---|
| Pairs of reads | 1,108,049 | 1,108,049 |
| Second reads | 1,108,049 | 1,108,049 |
| Bases | 120,536,715 | 120,536,715 |

`samtools import` puts both files together into one BAM file. It stops if a file breaks off in the middle.

Both files must have the same number of reads. If one has more, the pairs no longer fit
together, and an aligner stops or, worse, pairs the wrong reads.

## Step: How long are the reads?

![Number of reads of each length](lengths.svg)

This MiSeq reads up to 251 bases, but only 19,944 of 2.2 million reads are that long. The average is 54,
and nothing is shorter than 35. So the reads were probably trimmed before they were handed in, with 35 as the
shortest length to keep. The archive's table does not mention it. It matters, because trimming a second time
removes good bases.

## What did we learn?

- Take size and checksum from the archive, and compare them after every download.
- Count reads and bases too. They show that the files hold what the archive describes.
- Look at the lengths of the reads. They tell what was done before you got them.
- `verify_checksum()` finds out by itself which kind of checksum you give it.
