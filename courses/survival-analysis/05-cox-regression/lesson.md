# What changes the risk? Cox regression

**The question.** Do older patients stay longer in hospital, and by how much?

**Why it matters.** The log-rank test compares groups, and age is not a group. It also gives a p-value and no size. The
model that David Cox published in 1972 takes numbers as well as groups, takes several at once, and says how large each
effect is. It is the most used model for time-to-event data.

**The goal.** Fit a Cox model and say in one plain sentence what its hazard ratio means.

## What you will learn

- What a hazard is, and how it makes a survival curve.
- How to read a hazard ratio and its interval.
- What the three tests of the whole model are.
- How to draw survival curves for a predictor that is a number.

## Data

The stays of 210 patients in hospital, and the survival of 228 people with advanced lung cancer. The second set comes with
R's survival package, where it is called `lung`.

## Step: What is a hazard?

The **hazard** is the rate at which the event happens now, among those who still wait for it. A constant hazard of 0.1 per
day means that each day about a tenth of the patients still in hospital goes home.

The figure shows three hazards and the curves they make. Where the hazard is high, the curve falls steeply. Where the
hazard dies down, the curve flattens out.

Cox's model says: hazard = baseline(t) x exp(b1 x1 + b2 x2 + ...). The baseline may have any shape, and the model never
has to know it. Each predictor multiplies it by a factor that stays the same at all times.

## Step: Does age change the length of the stay?

`cox_ph` takes a formula like the one of a linear model. The coefficient of age is -0.053. It is negative, so with more
years the hazard of being discharged falls, and the stay gets longer.

The event is something good here. The word "hazard" does not know that.

## Step: How do you read a hazard ratio?

Take exp of the coefficient: 0.948. Each further year multiplies the hazard by 0.948, which is 5.2 percent less. The
interval from 0.937 to 0.960 does not hold 1, the value of no effect.

Over several years the ratios multiply. A patient ten years older has 0.948^10 = 0.59 times the hazard, 41 percent less.
Turned around, a patient ten years younger has 1 / 0.59 = 1.70 times the hazard, 70 percent more. (The course's text says
59 percent there; the ratio has to be turned around first.)

## Step: Is the model better than none?

Three tests compare the model with one that has no predictors: the likelihood ratio, Wald and score tests. With many events
they agree, as they do here. When they do not, prefer the likelihood ratio.

The concordance is the topic of the next lesson.

## Step: How do you draw a curve for a number?

A Kaplan-Meier curve needs groups. The model can do better: it gives the expected curve for any age. The figure takes the
ages that cut the patients into quarters, 49, 59 and 69 years. After 20 days 4 percent of the youngest of the three are
expected to be still there, and 33 percent of the oldest.

## Step: Do age and lost weight matter in lung cancer?

These are the data of the course's exercise. `status` is 1 for censored and 2 for dead, so it is recoded to 0 and 1 first.

Age matters a little: five years more give 1.10 times the hazard of dying, with p = 0.04. For the weight lost in the last
six months there is no evidence, with p = 0.83.

With both in one model the p-value of the whole becomes 0.07. That does not make age less important. The test now also
pays for a second predictor that explains nothing. And 14 patients whose weight loss is unknown have dropped out, so the
two models do not even describe the same patients.

## Step: Is this the log-rank test again?

Put surgery, which is a group, into a Cox model. The score test gives 11.83, and the log-rank test gives 11.71. They are
the same test, apart from how they count patients who are discharged on the same day.

So the log-rank test is the simplest case of Cox's model. What the model adds is the size: with surgery the hazard of being
discharged is 0.60 times as high, from 0.45 to 0.81.

## Step: Are these the numbers of the course?

69 numbers that the course prints, beside ours. All agree. The course takes the fifth power of a rounded hazard ratio
twice, and for the comparison we do the same.

## Exercises

1. How does the hazard of being discharged change with a weekend admission, and is that more than chance?
2. Compare a patient of 80 with one of 50. How many times the hazard does the older one have?
3. Put the type of hospital into a model. How many coefficients does it have, and what do they compare?

## Common mistakes

- **Reading a hazard ratio of 0.6 as "40 percent longer".** It says something about the rate, not about the time.
- **Forgetting the unit.** The ratio of one year looks tiny, and that of thirty years is large.
- **Forgetting which event is meant.** A ratio below 1 is good news for a death and bad news for a discharge.
