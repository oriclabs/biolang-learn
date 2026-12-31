# Two groupings at once: does one change the effect of the other?

**The question.** People were weighed after a time with or without a running programme. Does running change the weight, and does it do
the same for women and men?

**Why it matters.** Many experiments change two things at once: drug and sex, water and light. You could test each by
itself. But then you miss the most interesting answer, that the effect of one *depends* on the other. This is called an
**interaction**.

**The goal.** See an interaction in a picture, test it with a two-way ANOVA, and read the table in the right order.

## What you will learn

- What an interaction is, and how it looks.
- How to write a model with one: `weight ~ sex * exercise`.
- Why you read the interaction first.
- Why the order of the terms can change the table.

## Data

Weights of 160 women and men, with and without running. Heights of 275 plants of two genotypes under three amounts of the
plant hormone auxin (simulated). Flowers in 27 plots of tulips with three levels of water and three of shade.

## Step: Who gained weight?

Look at each grouping by itself, then at both together. Runners weigh less, and men weigh more. The third plot shows something
that the first two hide: the gap between runners and the others is wide for women and small for men.

## Step: Do the lines run side by side?

This is the plot to remember. Each dot is the mean of one group. If running had the same effect on both sexes, the two
lines would be parallel. They are not: women who run weigh 9.0 less, men 2.7.

It does not matter which grouping goes on the *x* axis. Try both, and show the one that is easier to read.

## Step: May the model be trusted?

`sex * exercise` is short for `sex + exercise + sex:exercise`: both effects and their interaction. The four pictures show
nothing to worry about.

## Step: What does the table say?

Read it **from the bottom up**. The interaction has *F* = 32.9 and p = 4.9e-8. So the effect of running depends on the
sex, and it makes no sense to state one effect of running for all.

> A two-way ANOVA showed a significant interaction between sex and exercise (F = 32.9 with 1 and 156 degrees of
> freedom, p = 4.9e-8).

The second table differs in one line: sex has 4,636 in place of 4,510. The four groups are not equally large. Then
R's `anova` asks what each term adds to the ones *before* it (type 1), while other programs ask what it adds to *all
the others* (type 2). Neither is wrong. Say which one you used. With groups of equal size there is no difference.

## Step: How do plants answer to auxin?

The first exercise of the course. The lines cross: auxin does to the mutant something else than to the control. The interaction has
p = 4.6e-25, so genotype and hormone can only be described together.

The Q-Q plot bends a little at the ends. With 275 plants this does not matter.

## Step: What do tulips need, water or light?

Water and shade are written as 1, 2 and 3 in this file. They are names of groups, not amounts, so the model needs
`factor(water)`. Without it you would fit straight lines.

Both matter, and they depend on each other (p = 0.01): shade hurts most where there is plenty of water. The scatter grows
with the number of flowers, so take this p-value as a rough one.

## Step: Are these the numbers of the course?

24 numbers that the course prints, from its R and its Python code, beside ours. All agree.

## Common mistakes

- **Reading the main effects although there is an interaction.** "Running lowers the weight by 5" fits neither women nor men.
- **Numbers that are names.** Treatment 1, 2, 3 must be made a factor.
- **Two t-tests, one significant and one not, taken for an interaction.** Exercise 3 shows that running works for men too. Only
  the interaction term tests whether the two effects differ.
