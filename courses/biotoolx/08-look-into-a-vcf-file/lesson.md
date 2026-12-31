# Look into a VCF file

**The question.** A VCF file holds the variants of thousands of people. How do you find one place, the
common variants, or everybody who carries a variant?

**Why it matters.** Such files are too large for a spreadsheet, and one wrong filter gives a wrong
answer that looks right. A few commands and an expression are enough for most questions.

**The goal.** Go through 903 variants of 3,202 people: header, places, frequencies, carriers and a
summary for three of them.

## What you will learn

- What the columns and the header of a VCF file say.
- How to choose variants by frequency, type and genotype.
- What the ratio of transitions to transversions tells about quality.

## Data

| File | What it holds |
|---|---|
| `people.vcf.gz` | 903 variants of chromosome 22 in 3,202 people of the 1000 Genomes Project |

## Step: What is in a VCF file?

The header explains every short name that follows. Each line after it is one variant: place, name,
both alleles, quality, filter, facts about all people (`INFO`), and then one column for each person.

## Step: How is one place found in a large file?

`index` writes where each part of the genome starts in the packed file. After that, `tabix` and
`bcftools view -r` go straight to a region. `index -s` tells the number of variants without reading
them.

## Step: Which variants are common?

An expression chooses: here single letters that at least 5% of the chromosomes carry. Only 112 of the
903 variants are that common. Most variants are rare, in this file as in any large group of people.

## Step: Who carries a variant?

`query` writes the fields you ask for. The part in square brackets is repeated for each person. In
`0|1`, 0 is the genome's allele and 1 the other one, and the line says that it is known which parent's
chromosome holds which.

## Step: How do the numbers look for a few people?

`view -s` keeps some people, and `-c 1` drops variants that none of them has. `stats` then sums up. A
change between A and G or C and T (a transition) is more common in nature than all others. The ratio
of 2.39 fits: whole genomes usually give about 2, and errors at random would give 0.5.

## Step: What if the lines are out of order?

An index needs sorted lines. `sort` puts them in order, also for files that do not fit into memory.
