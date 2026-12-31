# One trait, many variants

**The question.** Does one of 7,774 variants go together with how much coffee people drink?

**Why it matters.** This is a genome-wide association study: the same simple test, made for each variant. It has found thousands of real links. It also finds false ones with ease, and one picture shows when that happens.

**The goal.** Clean the genotypes, test each variant, and find out whether the result can be believed.

## What you will learn

- How reads can contradict a genotype.
- What Hardy-Weinberg equilibrium is, and why studies check it.
- How to test all variants at once, and to read a Manhattan plot.
- How a Q-Q plot reveals a study that went wrong.

## Data

The files of the first lesson: genotypes of 284 people, and an invented trait, cups of coffee.

The lesson follows a part of the [first tutorial of Hail](https://hail.is/docs/0.2/tutorials/01-genome-wide-association-study.html), a program for genotypes of very many people, and compares the numbers it prints with ours. The genotypes are a small part of the 1000 Genomes Project, made for that tutorial. The two traits are invented, so nothing here says anything about real coffee.

## Step: Keep the people with good data

The rules of the first lesson leave 250 of 284 people.

## Step: Does each genotype fit its reads?

Someone with one of each letter should have about half of the reads with each. We drop such a genotype when the alternate letter has less than a quarter or more than three quarters of the reads. Someone with two equal letters may have at most a tenth of others.

3.60 percent of the genotypes do not fit, and nine in ten of these have one of each letter. We also drop those without any count of reads.

This rule is strict for so few reads: with 4 reads, 1 and 3 still pass, but 0 and 4 do not. It removes some correct genotypes too.

## Step: Which variants are usable?

A variant that hardly anyone has cannot be tested with 250 people, so we ask for an alternate letter in more than 1 percent of the chromosomes.

If people choose their partners without regard to a variant, the three genotypes occur in fixed shares. This is **Hardy-Weinberg equilibrium**. A variant far from it often is a reading error. We drop those with a p-value below 1 in a million, by the exact test.

This leaves 7,774 variants, as in the tutorial. Note that the last rule took away 1,321. In a study of people from several continents, a variant can be out of balance simply because it is common in one place and rare in another. Many studies therefore make this check within each ancestry.

## Step: Does a variant go with coffee?

For each variant we fit a line: coffee against the number of alternate letters. Its slope is the change for each letter. A missing genotype gets the mean of the others, as in the tutorial.

Eight variants do not vary any more, as all have the alternate letter, so 7,766 are tested. The **Manhattan plot** shows each as a point, along the genome and with small p-values at the top. The line is at 5e-8, the usual limit.

Three variants pass, on chromosomes 4, 8 and 14. A real link should look like a tower, since neighbours are inherited together. These are single points above a high crowd.

## Step: Can the list be believed?

If no variant mattered, 5 percent would have a p-value below 0.05. Here it is 29 percent: 2,249 of 7,766.

The **Q-Q plot** compares the p-values with those expected by chance. The points should follow the line and leave it only at the end. Ours leave it at once.

The **inflation factor** puts this into one number: 1 is good, and we have 3.54. Something else goes together with both the genotypes and coffee. The next lesson finds it.

## Exercises

1. How many variants did the 1 percent rule remove?
2. Of 125 people 100 have two reference letters, 25 two alternate ones, and nobody one of each. What does the exact test say?
3. Leave out people without a genotype instead of giving them the mean. What is the inflation factor?

## Common mistakes

- Reporting the variants above the line without looking at the Q-Q plot.
- Dropping variants out of balance in a mixed study without asking why they are.
- Correcting for 7,766 tests and thinking that this also takes care of a hidden cause. It does not.
