# Do two groups really differ?

**The question.** Guppies live in two rivers of Trinidad, the Aripo and the Guanapo. The fish of the Aripo look
longer. Is that a real difference, or the luck of who was caught?

**Why it matters.** Treated against untreated, male against female, one site against another: this is the most
common comparison in biology, and there are several tests for it. The data decide which one fits.

**The goal.** Compare two separate groups, check what the test assumes, and see what to do when the checks
disagree.

## What you will learn

- What Student's t-test assumes: normal groups with equal spread.
- Two tests for equal spread, Bartlett's and Levene's, and why they can disagree.
- When to use the Mann-Whitney U test, and Welch's t-test.
- How to report a difference with its interval.

## Data

Lengths of 39 guppies from the Aripo and 29 from the Guanapo, in mm, and the cholesterol in the blood of 6 female
and 7 male turtles.

## Step: How long are the fish in the two rivers?

On average 20.3 mm in the Aripo and 18.3 mm in the Guanapo. The boxes hardly overlap, but the whiskers do. The
question is how often chance alone would give such a distance if both rivers had the same kind of fish.

## Step: Is each group normal?

Each group is checked by itself. If you put both together, two different means would look like one odd shape.

The Guanapo fish pass the Shapiro-Wilk test (p = 0.18) and the Aripo fish do not (p = 0.03). The Q-Q plot shows
why: one long fish of 26.4 mm. With 39 values the t-test does not mind such a small bend, since it works on means,
and means are close to normal long before the values are.

## Step: Do the two groups spread equally?

Student's t-test also assumes the same spread in both groups. The two tests disagree:

- **Bartlett's test** gives p = 0.034: not equal. It trusts the data to be normal, and one of ours is not quite.
- **Levene's test** gives p = 0.19: no reason for doubt. It looks at distances from the median and does not mind
  odd shapes. Here it is the one to believe.

## Step: Do the means differ?

Student's t-test gives *t* = 3.84 with 66 degrees of freedom, p = 0.00028. The difference is 2.03 mm, and with 95%
confidence between 0.98 and 3.09 mm.

> A Student's t-test showed that male guppies of the Guanapo (mean 18.3 mm) are shorter than those of the Aripo
> (20.3 mm), p = 0.0003.

**Welch's t-test** does without equal spreads. It gives p = 0.00067, the same answer. Many statisticians use it
always. R's `t.test` and BioLang's `ttest` do so unless you ask for the other one.

## Step: And without a normal shape?

The **Mann-Whitney U test** ranks all 68 fish and asks whether one river has more than its share of the high ranks.
U is 841. That is the number of pairs, one fish from each river, in which the Aripo fish is the longer one (a tie
counts half), out of 39 × 29 = 1,131. So in 74% of the pairs the Aripo fish wins. p = 0.00065.

## Step: Do male and female turtles differ?

The course's exercise: is the cholesterol of male and female turtles the same? Go through the tasks yourself first.

Both groups pass the checks, though with six and seven animals the checks can hardly fail. The t-test gives
p = 0.54 and the Mann-Whitney test p = 0.53. There is no sign of a difference. With so few animals, a difference would
have to be large to show.

## Step: Are these the numbers of the course?

23 numbers that the course prints, from its R and its Python code, beside ours. All agree.

## Common mistakes

- **Choosing the test after seeing the p-values.** Decide by the data's shape, before you test.
- **Checking the normal shape of both groups in one heap.** Check each group, or what is left after taking off the means.
- **Using this test for the same animals measured twice.** Then the pairs carry information: see the
  [next lesson](../03-paired-samples/).
