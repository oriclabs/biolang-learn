# Does a predictor matter? Tests by deviance

**The question.** You have a logistic model with several terms. Which of them do you need, and is the model any good at all?

**Why it matters.** The table of coefficients has a p-value on each line, but it does not always answer your question. It tests one coefficient at a
time, against a reference group. A term with three groups has two lines.

**The goal.** Compare models with a likelihood ratio test: against no predictor at all, and with one term taken out.

## What you will learn

- What the deviance measures.
- How to compare two models, one inside the other.
- How to test every term in turn.
- How much a single observation can matter.

## Data

The diabetes tests, the shuttle's seals and the rats' levers of the last two lessons.

## Step: What is a deviance?

The deviance is the distance from the perfect model, which gives every row its own value. Small is good. It takes the place of the
sum of squares in a linear model.

- **Null deviance:** no predictor, only the mean. 936.60.
- **Residual deviance:** your model. 748.01.

With glucose, blood pressure and their interaction in the model, only glucose has a small p-value in the table of coefficients.

## Step: Is the model better than none?

Take the difference of the two deviances. If the extra terms were useless, it would follow a chi-square distribution, with as
many degrees of freedom as there are extra terms. Here it is 188.6 with 3, and p = 1.2e-40.

For such a p-value do not write `1 - pchisq(...)`: that gives 0. Ask for the upper tail.

## Step: Which term does it need?

Compare the full model with one that lacks the term. The interaction lowers the deviance by 0.63, which is nothing (p = 0.43).

`anova()` with a family does this for every term in turn. Remember that each term is tested after the ones above it, so the order
matters.

## Step: Did the temperature matter for the seals?

Yes: the deviance falls by 21.99, and p = 0.000003.

## Step: And without the flight at 53 degrees?

The coldest flight had five damaged seals of six. How much does the answer hang on it? Without it the slope is flatter and
p = 0.053.

This does not mean that the flight should go. It is real, and it is the closest thing to 31 degrees that anybody had seen. It means that
you should say how much rests on it.

## Step: What do the rats' levers depend on?

On all of it. The model beats no predictor (p = 2.5e-12), age matters (p = 0.00002), and stress acts differently on females and males
(p = 5e-9).

Age has 17.87 here and 12.22 in the table, because the table tests it before the interaction is in. Say which of the two you
report.

## Step: Are these the numbers of the course?

29 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Comparing models of different data.** Both must have the same rows. A missing value in one predictor can drop some without a word.
- **Comparing models that are not one inside the other.** For those use the AIC, in the next lesson.
- **Testing a main effect while its interaction stays in.**
