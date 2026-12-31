# What does the model say, and what does it expect?

**The question.** A patient of 70 comes in for surgery on a Tuesday. How long will the stay be?

**Why it matters.** A table of coefficients answers nobody's question. The same model can say in plain words what each
predictor does, and it can draw the curve of a patient who was not in the study.

**The goal.** Explain a Cox model to a colleague, and use it for a new case.

## What you will learn

- How to read hazard ratios when there is an interaction.
- What the risk of a new patient is compared with.
- How to get the survival at a given day and the median time.
- When not to trust a prediction.

## Data

The stays of 210 patients in hospital, the visits of 89 people to a shop on the web, and 29 penguin eggs.

## Step: How do you read each hazard ratio?

Subtract 1 and take percent. A weekend admission has a ratio of 0.80, so the hazard of being discharged is 20 percent
lower, when age and surgery are the same. Each year of age takes away 4.9 percent, for patients without surgery.

## Step: What does surgery do in a model with an interaction?

The row of surgery says 0.95, which looks like nothing. But it is the ratio at age 0. At any other age, multiply it by
the interaction once for each year.

At 40 years surgery gives 0.72 times the hazard, at 60 years 0.63 and at 80 years 0.55. So surgery does lengthen the stay
at all the ages that occur. Never read that row without the other.

## Step: How good is the model as a whole?

The likelihood ratio test gives 85.4 with p = 1.2e-17, so the model is far better than none. The concordance is 0.70. It
puts 70 percent of the pairs in the right order, which is useful for groups of patients and weak for a single one.

## Step: How risky is a new patient compared with others?

`cox_predict` takes a table of new patients. Its **risk** compares each one with a reference: the mean of each
predictor that is a number, and 0 for a predictor of zeros and ones. This is the rule of R's survival package.

The patient of 50 has a risk of 1.00, that of 70 has 0.40, and that of 90 has 0.20. The numbers are for comparing
patients within this model. Alone they mean little.

## Step: How likely is it that they are still there?

The probability at a given day needs no reference. After 20 days, 12 percent of patients like the first are expected to
be there still, 43 percent like the second and 66 percent like the third. For the first it falls to 2.2 percent by day 40
and to 0.28 percent by day 60. (The course's text says 0.2 percent by 40 days, but its output has 0.022.)

Day 100 has no answer: nobody was watched for so long.

The median stays are 7.5, 15.5 and 38.5 days. So the patient of our question will probably need about two weeks, with an
interval from 13 to 27 days for that median. The third has no upper limit. Few patients are 90 and few stay so long.

## Step: When do two new eggs hatch?

An egg of experienced parents at 16 degrees has an expected median of 5 days, and one of first-time parents at 12 degrees
has 15 days. Most of the difference comes from the parents.

Both eggs lie within the ranges of the study, 8.5 to 16.4 degrees and 45 to 56 g. Outside of them the model would answer
just as readily, and nothing would support the answer.

## Step: Does the discount work better on laptops?

The offers of the last lesson, read the same way. On a desktop a discount gives 1.03 times the hazard of buying, and on a
mobile 2.25 times. The second number combines two coefficients. The interaction had p = 0.10, so treat it as a hint
for the next study.

## Step: Are these the numbers of the course?

54 numbers that the course prints, beside ours. All agree.

## Exercises

1. How likely is a patient of 40, without surgery and admitted on a weekday, to be home after 10 days? Use the model
   without the interaction.
2. What is the median stay of the same patient with surgery?
3. How far do the models with and without the interaction differ for the patient of 70 with surgery, on day 20?

## Common mistakes

- **Taking the interval of the median for the range of stays.** Half of such patients stay longer than the median, some
  much longer.
- **Predicting outside the data.** The model does not warn you.
- **Reading a prediction as a cause.** These patients were not assigned to surgery at random.
