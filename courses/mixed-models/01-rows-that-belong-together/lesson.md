# Rows that belong together

**The question.** Sixteen harvests were weighed on eight fields. How many independent observations are that?

**Why it matters.** Nearly every test assumes that the rows do not depend on each other. Measuring the same field, mouse
or patient twice gives two rows, but not twice the evidence. Counting them as if it did is called
**pseudoreplication**, and it makes chance look like a discovery. No plot reveals it: you have to know how the data was made.

**The goal.** Recognize rows that belong together, and know what a mixed model does with them.

## What you will learn

- How to find the unit that was really studied.
- How often a test is wrong when it counts too many rows.
- What fixed and random effects are.

## Data

The yield of two varieties on eight fields, watered in four ways. The lessons follow the course
[Mixed effects models](https://cambiotraining.github.io/stats-mixed-effects-models/) of the University of Cambridge,
chapter by chapter, and compare the numbers it prints with ours.

## Step: What was measured, and on what?

Each **field** got one of the four ways of irrigation, and each was split in two halves, one for each variety. So a
field gives two rows. In the picture the two points of a field lie close together, while the fields differ a lot. Good
soil helps both halves.

## Step: What happens when every row counts?

To ask whether irrigation matters, an analysis of variance on all rows compares the four ways with 12 degrees of
freedom left over. But only eight fields were watered. The second half of a field was not watered independently of the
first: it is a **technical replicate** as far as irrigation is concerned.

## Step: What happens when every field counts once?

The simplest honest way is to average the two halves. Eight means remain, two for each way of irrigation, and 4 degrees
of freedom. F falls from 1.07 to 0.39 and the p-value rises from 0.40 to 0.77.

Here both say that there is no evidence. The next steps show that this is luck.

## Step: How alike are the rows of one field?

A mixed model splits the scatter in two: a variance **between** fields, 16.2, and one **within** fields, 2.1. So 88
percent of the scatter is between fields. This share is called the intraclass correlation.

With it one can say what the rows are worth. Two rows that are so alike count for little more than one: 16 rows tell
about as much as 8.5 independent ones. That is for a question about whole fields, such as irrigation.

## Step: What does a mixed model do with all rows?

Averaging throws away what the halves can tell about the varieties. A mixed model keeps every row and is told that they
belong together:

- **Fixed effects** are what we ask about: irrigation and variety. We want to know the value for each level.
- **Random effects** are where the rows come from: the field. These eight stand for many others, and we ask only how
  much fields differ. At least five or so levels are needed to estimate that.

In BioLang, as in R, `(1 | field)` says that each field has a level of its own.

Compare the two columns of errors. For irrigation, which differs between fields, both are 4.28. For the variety, which
differs within fields, the error falls from 4.28 to 1.45, because the halves of one field are compared with each other.
A model that knows which rows belong together is not merely more careful. Where it can be, it is also sharper.

## Step: How often would the wrong count mislead us?

Let the computer make fields on which irrigation does nothing, a thousand times, with the two variances found above. A
good test then says "p < 0.05" in 5 percent of the cases. Counting every row, it does so in about 40 percent. Counting
every field once, in about 5.

The three languages draw different random numbers, so their shares differ a little and are not compared.

## Step: Are these the numbers of the course?

The course fits this mixed model in its chapter on fitting. The table compares what it prints with ours. The two tests
and the simulation of this lesson are our additions.

## Exercises

1. Which of the three columns can be a random effect, with at least five levels that stand for many others?
2. Suppose each field were cut into 10 plots, not 2. How many independent rows would the 80 be worth?
3. How many would they be worth if fields did not differ at all?

## Common mistakes

- **Taking the number of rows for the sample size.** Ask what was treated or chosen independently.
- **Hoping that a plot will show it.** Only the design of the experiment tells.
- **Making a random effect of a column with two or three levels.** So few cannot tell how much levels differ.
