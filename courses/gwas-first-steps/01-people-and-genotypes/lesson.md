# People and genotypes

**The question.** Who is in our study, what was measured in each person, and whose data can be trusted?

**Why it matters.** A study of genotypes looks for small differences between many people. A few badly read samples can make such differences, or hide them. So the first hours go into looking at the data, not into testing.

**The goal.** Read the genotypes of 284 people at 10,879 places, and decide which people stay.

## What you will learn

- How a VCF file holds many people.
- Why a study is described by its own people, not by those of a larger table.
- What depth, quality and call rate say about a sample.
- How to set a limit and see what it removes.

## Data

A VCF file of 16 MB with genotypes, and a table with ancestry, sex and two invented traits of 3,500 people.

The lesson follows a part of the [first tutorial of Hail](https://hail.is/docs/0.2/tutorials/01-genome-wide-association-study.html), a program for genotypes of very many people, and compares the numbers it prints with ours. The genotypes are a small part of the 1000 Genomes Project, made for that tutorial. The two traits are invented, so nothing here says anything about real coffee.

## Step: What is in the file?

Each row of the file is a **variant**: a place where people differ, with the letter of the reference and the alternate one. Each person has a column. We keep a genotype as the number of alternate letters: 0, 1 or 2.

Beside it are the reads it was made from. HG00096 was read 4 times at the first place, always with the reference letter. That is thin evidence, and its quality is 12: about 1 chance in 16 of being wrong.

## Step: Who are these people?

The table lists 3,500 people, but we have genotypes of only 284. The two groups are not alike. Here 25 percent are of East Asian ancestry, against 18 percent in the table, and the mean of the coffee trait is 4.42 against 3.98.

Always describe the people you analyse.

The five codes are African (AFR), American (AMR), East Asian (EAS), European (EUR) and South Asian (SAS) ancestry.

## Step: Which letters change into which?

The counts come in pairs. C to T and G to A are the same change, seen from the two strands of DNA, and so they are about equally frequent (2,418 and 2,367).

Changes between C and T, and between A and G, are called **transitions**. They are by far the most common, as in every healthy set of variants.

## Step: How deep was each genotype read?

Most genotypes rest on 3 to 10 reads. With so few, a person with two different letters may show only one of them by chance. With 4 reads that happens 1 time in 8.

## Step: Whose data can be trusted?

The **call rate** is the share of places where a person has a genotype. Those with few reads have a low call rate and a low quality, so one picture of depth and call rate shows nearly everything.

We keep people with a mean depth of at least 4 and a call rate of at least 0.97. The first rule leaves 266 people and the second 250, as in the tutorial. The limits are choices. Look at your own picture before you set them.

## Exercises

1. How many transitions are there for each other change?
2. Who has the lowest call rate?
3. How many of the 284 people are women?

## Common mistakes

- Describing the whole table instead of the people who were measured.
- Taking a missing genotype for 0. It is unknown, not a reference.
- Copying limits from another study. A depth of 4 is low, and right only for data like these.
