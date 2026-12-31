# How many variants does a benchmark hold?

**The question.** The Genome in a Bottle project publishes a list of trusted variants for one person,
and a table that counts them. Do we find the same counts in the file?

**Why it matters.** Laboratories test their variant callers against this list. A count that
does not agree tells you that a file is damaged, that it is another version, or that two programs
mean different things by "insertion". You want to know which before you compare anything else.

**The goal.** Count 3.8 million variants by kind, and set the result beside the published table.

## What you will learn

- How to read alleles and genotypes from a VCF file.
- What single bases, insertions and deletions are, and why some variants are neither.
- What transitions and transversions are, and why their ratio is a quick check.
- Why two honest programs can count differently.

## Data

HG001 is a woman of European ancestry from Utah, also known as NA12878. Her genome has been
read by many laboratories with many machines. Version 3.3.1 of the benchmark keeps the variants
on which the methods agree, on chromosomes 1 to 22 and X of the genome GRCh37. The file has 131 MB.

The counts to compare with stand in the project's
[notes on its versions](https://ftp-trace.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/README_v4.2.1.txt),
under "Details for GRCh37". They were made with another program, RTG Tools.

## Step: What is in the file?

Each line is a place where this person differs from the reference genome. `REF` is what the
reference has, `ALT` what was found. The genotype says what each of the two copies has: `A|G` means
that one copy has A and the other has G.

Only these letters are needed here. The same ones come up again and again: 3.8 million variants
have 64,222 different combinations. The program counts each combination first, and looks at it once.

## Step: How many variants of each kind are there?

`GTC` to `GTCTC` looks like a change of five letters, but only `TC` is new. So the letters that both
have at their ends are taken off first. If nothing of the reference is left, it is an insertion. If
nothing of the new allele is left, it is a deletion. If both have something left, or if one copy has
an insertion and the other a deletion, it is counted as mixed.

| | Published | Here |
|---|---|---|
| Variants | 3,843,181 | 3,843,181 |
| Single bases | 3,271,601 | 3,271,601 |
| Insertions | 268,387 | 268,387 |
| Deletions | 287,319 | 287,319 |
| Mixed ("Indels") | 15,874 | 15,874 |
| Single bases, copies differ / are equal | 1,975,346 / 1,296,255 | the same |
| Transitions / transversions | 3,090,872 / 1,477,889 | the same |
| Phased genotypes | 3,788,674 | 3,788,674 |

Without taking off the shared letters, 268,669 insertions come out instead of 268,387. Neither
number is a mistake in counting. They answer slightly different questions, so say which rule you used.

A **transition** swaps two bases of similar shape, A with G or C with T. All other swaps are
**transversions**. There are twice as many ways to make a transversion, but transitions
happen more easily. In a whole human genome the ratio is near 2.1; here it is 2.09. Random errors would give
0.5, so a low ratio is a warning.

A genotype is **phased**, written with `|`, if it is known which alleles lie on the same copy of the
chromosome.

**One difference is left.** Among the mixed variants the notes count 15,600 with different copies and
274 with equal ones. The letters in the file give 15,606 and 268. We do not know why these 6 of
3.8 million are counted another way.

## Step: How long are the insertions and deletions?

![Number of insertions and deletions of each length](lengths.svg)

Half of them are a single base long, and longer ones are rarer. The bars for 4 and 8
stand out from their neighbours. Many of these come from short repeats such as `CACACACA`, where the
copying of DNA slips by one or more whole units.

## What did we learn?

- A published count is a good test of a file, a program and your own rules.
- Shared letters at the ends must go before insertions and deletions are counted.
- The ratio of transitions to transversions is a quick check of any list of human variants.
- If a small difference is left, say so, and say how large it is.
- More published numbers, compared in the same way, are on the
  [conformance page of BioToolX](https://biotoolx.biolang.dev/conformance.html#published).
