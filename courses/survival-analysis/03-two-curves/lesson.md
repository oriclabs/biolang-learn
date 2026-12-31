# Do two curves differ? The log-rank test

**The question.** Patients with surgery seemed to stay longer in hospital. Could that be chance?

**Why it matters.** Two curves always differ a little. A test says how often a difference this large would come up if the
groups did not differ at all. For survival curves that is the log-rank test, also called the Mantel-Cox test. It does for
two curves what a t-test does for two means.

**The goal.** Run the test, know where its number comes from, and know when to distrust it.

## What you will learn

- What the log-rank test compares.
- What "expected events" are.
- Which two things the test takes for granted.

## Data

The stays of 210 patients in hospital, and the days until 38 pieces of fruit went off.

## Step: Does surgery make a difference?

The null hypothesis is that both groups have the same survival curve. The chi-square of 11.7 gives p = 0.0006, so curves
this far apart would be rare if surgery did not matter.

## Step: Where does that number come from?

Take each day on which somebody goes home. On day 1 there are 204 patients, 113 of them without surgery, and 7 are
discharged. If surgery made no difference, 7 x 113 / 204 = 3.9 of the 7 would be from the group without surgery.

Add up those numbers over all the days. Without surgery one expects 89.2 discharges, and there were 112. The test
measures how far apart the expected and the observed are.

Censored patients count among those at risk for as long as they are followed.

## Step: Does sex make a difference?

There is no sign of it. The observed and the expected are almost the same, and p = 0.83.

## Step: Which fruit goes off first?

These are the data of the course's exercise. A piece of fruit is censored when somebody eats it. The curve of the bananas
falls at once. The curve of the oranges never reaches one half, so oranges have no median here.

The log-rank test compares the whole curves and needs no median. It gives p = 0.001: the two fruits differ.

## Step: May you trust the test?

It takes two things for granted, and no test can check them for you. Think about how the data was made.

**The rows are independent.** Fruit is bought in bunches, and one ripe banana ripens its neighbours. So the pieces are not
independent, and the p-value is too small. The same goes for eggs of one nest or tyres of one bicycle.

**Being censored says nothing about the event.** A piece of fruit that looks ripe is more likely to be eaten, which is
just before it would go off. Runners who struggle leave the marathon early. Such censoring is *informative*, and it bends
the curves. Very different shares of censored are a warning: 11 percent of the bananas were eaten in time, and 70 percent
of the oranges.

The test is also at its best when the hazards are **proportional**, which means that one group has the same advantage
at all times. If the curves cross, it easily misses a difference. Later lessons check this.

## Step: Are these the numbers of the course?

16 numbers that the course prints, beside ours. All agree.

## Exercises

1. The course asks this and gives no answer: do the parts of the two makers in `parts.csv` differ?
2. Does it matter for the length of the stay whether a patient is admitted at a weekend?

## Common mistakes

- **Giving a p-value without the curves.** It says nothing about the direction or the size of the difference.
- **Reading a large p as "no difference".** It says that this data does not show one.
- **Testing first and thinking about the censoring later.**
