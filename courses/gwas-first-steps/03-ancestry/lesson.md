# Ancestry

**The question.** What made the first study go wrong, and what is left when we put it right?

**Why it matters.** People from different places differ in many variants. They also differ in what they eat, where they live and how they were chosen for the study. Without care, each variant that differs between places seems to cause whatever else differs.

**The goal.** See ancestry in the genotypes, put it into the model, and test again.

## What you will learn

- How principal components show where people come from.
- How to add covariates to an association study.
- What a real signal looks like beside a false one.
- How to count by groups of people and of variants at once.

## Data

The files of the first two lessons.

The lesson follows a part of the [first tutorial of Hail](https://hail.is/docs/0.2/tutorials/01-genome-wide-association-study.html), a program for genotypes of very many people, and compares the numbers it prints with ours. The genotypes are a small part of the 1000 Genomes Project, made for that tutorial. The two traits are invented, so nothing here says anything about real coffee.

## Step: Repeat the checks of lesson 2

We begin with the same 250 people and 7,774 variants.

## Step: What do the genotypes say about ancestry?

We put each variant to the same scale and look for the directions in which people differ most: the **principal components**. The computer is not told where anyone comes from.

Yet the first component sets people of African ancestry apart, and the second East Asian from European ancestry. People of American ancestry lie in between, as many have ancestors from several continents. The first two values, 18.1 and 10.0, are far larger than the rest.

The invented coffee trait differs between the groups too, from 3.5 cups (AFR) to 5.2 (EAS). That is the hidden cause: whatever is common in one group goes with its coffee.

The sign of a component has no meaning. In the picture of R the second one points the other way.

## Step: Test again, with ancestry in the model

We add sex and three components as covariates. Now a variant has to explain what ancestry does not.

The inflation factor falls from 3.54 to 1.07, and the points of the Q-Q plot follow the line until the end. The peaks on chromosomes 4 and 14 are gone. On chromosome 8 stands a tower of five variants, and two of them pass the limit.

We use the components and not the reported ancestry, because they also place people between the groups.

## Step: What is behind the best variant?

Always look at the data behind a result. For 8:19600329 the mean is 3.7 cups with no alternate letter, 4.5 with one and 5.3 with two. Each letter adds about three quarters of a cup.

The groups overlap widely. The variant says something about the mean of many people and almost nothing about one of them.

## Step: Count by people and by variants

The last part groups both ways. First we count genotypes with one of each letter by ancestry and chromosome. Then we compare depth and quality for rare and common variants, and for people with and without purple hair, the other invented trait.

Quality is higher for common variants, 37 against 24. Hair makes no difference, as it should be: if it did, we would suspect the laboratory.

These counts are the way into tests of rare variants, which are too few to be tested one by one.

## Exercises

1. Use only the first component as a covariate. What is the inflation factor?
2. Use the reported ancestry instead of components. Is that better?
3. How much of the differences in coffee do the three components explain together?

## Common mistakes

- Leaving ancestry out because all people were recruited in one city.
- Reading a component as a race or a country. It is a direction in these data, with these people.
- Calling the best variant the cause. It may only be a neighbour of it.
