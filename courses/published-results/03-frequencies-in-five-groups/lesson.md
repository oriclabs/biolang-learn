# Do the genotypes give the published frequencies?

**The question.** The 1000 Genomes Project read the genomes of 2,504 people and published, for each
variant, how frequent it is in five parts of the world. The genotypes of all these people are in the
same file. Do they give the same frequencies?

**Why it matters.** Frequencies decide which variants are worth a closer look: one that a quarter of
healthy people carry is unlikely to cause a rare disease. A frequency also depends on who was counted, so it
helps to know how such a number is made.

**The goal.** Count the alleles of one million bases again, for each group of people, and compare
with the frequencies in the file.

## What you will learn

- How an allele frequency is counted from genotypes.
- How to take some people out of a large VCF file.
- Why a variant can be common in one group and absent in the others.
- Which people have the most variants, and why.

## Data

The final release of the project (phase 3, May 2013) on the genome GRCh37.

| File | What it holds |
|---|---|
| `chr22.vcf.gz` | variants of chromosome 22 and the genotypes of 2,504 people, 206 MB |
| `chr22.vcf.gz.tbi` | its index, so that a region is found without reading the whole file |
| `people.panel` | each person's sample name, population and group |

The lesson uses the bases 36,000,000 to 37,000,000. On the
[conformance page of BioToolX](https://biotoolx.biolang.dev/conformance.html#published) the same is
done for the whole chromosome: all 1,103,547 variants agree.

## Step: Who are the 2,504 people?

They come from 26 populations, put together in five groups: Africa (AFR), the Americas (AMR), East Asia
(EAS), Europe (EUR) and South Asia (SAS). The groups describe where families come from, not where people live
now: AFR also has people from Barbados and the southwest of the USA. The program writes one list of
names for each group.

## Step: Do the genotypes give the published frequencies?

Everybody has two copies of chromosome 22. If 661 people are looked at, there are 1,322 copies. The
frequency of an allele is the number of copies that have it, divided by 1,322.

`bcftools view -S` keeps the people of a list and counts again: `AC` is the number of copies with
the allele, `AN` the number of all copies. The published values have four digits, so
the two may differ by half of the last digit at most.

All 31,117 variants agree in all five groups.

## Step: Where does one variant of a gene occur?

At base 36,661,906 lies a well-studied variant of the gene *APOL1*, known as part of "G1". It is found on 26 % of the
copies in the African group, on 0.9 % in the American group, and on none in the other three.

The protein of this gene kills some of the parasites that cause sleeping sickness, and this form
also works against a parasite that resists the usual one. That is thought to be why it became
common in parts of Africa. People with two changed copies more often get kidney disease
([Genovese and others, 2010](https://doi.org/10.1126/science.1193032)).

A study with Europeans only would never have seen this variant.

## Step: Which group has the most variants?

![Number of variants found in each group](groups.svg)

The African group has 15,265 of the 31,117 variants, about half as many again as each of the others.
People have lived in Africa for the longest time, and only some of them left. Those who
moved away took a part of the variants with them.

The groups are not equally large, and more people show more rare variants. Size alone does not
explain it, though: the American group is the smallest here and still has more variants than East Asia.

## What did we learn?

- A frequency is a count of copies, divided by all copies that were looked at.
- Counted again from the genotypes, the published frequencies are right.
- Always ask in which people a frequency was measured.
- Most human variation is found in Africa.
