# Compare and join files of variants

**The question.** You have variants from two sources. Which are the same, which are known, and how do
you put the files together?

**Why it matters.** One variant can be written in several ways. A comparison that does not see this
reports differences that are none, and misses matches in medical databases.

**The goal.** Write variants in one way, mark doubtful ones, take names from dbSNP, find what files
share, join samples and parts, and write out the sequence of a sample.

## What you will learn

- What normalising does, and when it is needed.
- The difference between marking and removing.
- When to use `merge` and when `concat`.

## Data

Small public test files of the nf-core project.

| File | What it holds |
|---|---|
| `gnomad.vcf.gz` | 3,500 variants of the gnomAD database |
| `dbsnp.vcf.gz` | 2,174 variants of dbSNP, same part of chromosome 22 |
| `human1.g.vcf.gz`, `human2.g.vcf.gz` | two samples |
| `virus1.vcf.gz`, `virus2.vcf.gz`, `virus.fa` | variants of two SARS-CoV-2 samples, and the genome |
| `people.vcf.gz` | variants of 3,202 people |
| `chr22.fa` | the part of chromosome 22 |

## Step: Do two files mean the same variant?

`norm` gives each allele a line of its own and moves insertions and deletions as far to the left as
they go. Its last lines tell what it did: of 2,174 variants, 40 were split and 9 moved. Do this to
both files before comparing them.

## Step: Which variants pass?

`filter -s` writes a word into the FILTER column and keeps every line, so you can still see later what
was doubtful and why. The limit of 1,000 is only an example; good limits depend on the program that
called the variants.

## Step: What is a variant called in dbSNP?

`annotate` copies columns from another file where place and alleles fit. The names are removed first,
to show that they come from dbSNP. Take them from the normalised file: from the file as it was, nine
variants fewer would get a name, as their allele is not the first of several on its line. Where several variants have the same place, BioToolX keeps the
order of your file, while BCFtools may change it; sorting at the end gives the same file from both.

## Step: Which variants do two files share?

`isec` writes four files: only in the first, only in the second, and shared, as each file has them.
With `-c none` it counts only variants with the same alleles.

## Step: How are two samples put together?

`merge` is for different samples: the lines of one place become one line with a column for each
sample. A place that is lacking in one file becomes `./.`, which means "not known" and not "as in the
genome".

## Step: How are the parts of one file joined?

`concat` is for the same samples in parts, for example one file for each chromosome.

## Step: How is a sample given another name?

`reheader` changes the header only, so it is quick also for large files.

## Step: How do the variants look in another program's format?

`convert` writes and reads the files of other programs, here the haplotypes that IMPUTE2 and SHAPEIT
use.

## Step: Which sequence does the sample have?

`consensus` puts the variants into the genome. It does not know where no reads lie: such places look
like the genome. For a virus, compare with the Ns of `samtools consensus` in the lesson on primers.
