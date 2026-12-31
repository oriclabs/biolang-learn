# Raw reads and a genome

**The question.** A sequencer gives two files of reads and a database gives a genome. Are the reads
good enough to go on with, and how do you get at one part of the files without opening everything?

**Why it matters.** Every analysis starts with these files. A problem seen here costs minutes; the
same problem found after alignment and variant calling costs days.

**The goal.** Check the quality of a hundred read pairs of a SARS-CoV-2 sample, put them into one
file and take them out again unchanged, and fetch single pieces of the reads and the genome.

## What you will learn

- How to read a quality report, and why a failed check is not always bad news.
- How paired reads are kept together in a SAM file.
- What an index is for, and what bgzip does that gzip does not.

## Data

A small public test set of the nf-core project, made from real reads.

| File | What it holds |
|---|---|
| `reads_1.fastq.gz`, `reads_2.fastq.gz` | 100 read pairs of a SARS-CoV-2 sample |
| `virus.fa` | the genome MT192765.1, 29,829 bases |

## Step: Are the reads good?

The quality of the bases is fine. The checks that fail compare the reads with what a random sample of
a large genome would look like; a hundred reads of a small virus cannot look like that. `readqc`
follows FastQC 0.12.1: apart from the order of sequences that were seen equally often, the two give
the same report. BioToolX also has `fastq stats`, a short count without a report.

## Step: How do the pairs go into one file?

`samtools import` puts both files into one SAM file. The flag tells the two apart: 77 is the first
read of a pair and 141 the second, both not aligned yet. `-R` writes down which sample they are from.

## Step: How do they come back out?

`samtools fastq` splits the pairs into two files again, and `samtools fasta` leaves the qualities
away. The bases and qualities are the same as before. Only the text behind the read names is gone,
as a SAM file has no place for it.

## Step: How is a genome packed so that a part can be read alone?

A gzip file can only be unpacked from its start. bgzip packs in blocks, and any program that reads
gzip can read it too. With the index of `faidx`, a program jumps to the right block: here to the
first 60 bases of the part around the start of the spike gene.

## Step: Can one read be found without reading them all?

`fqidx` does the same for reads. The index holds the place of each read, so the fifth is found
directly. The FASTQ file must be plain text or packed with bgzip.

## Step: What does a header need to know of the genome?

`samtools dict` writes the lines that say which genome a file belongs to: name, length and a
checksum of the sequence. With the checksum, a program notices when it is given another genome.
