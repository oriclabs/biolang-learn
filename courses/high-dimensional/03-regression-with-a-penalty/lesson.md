# Regression with a penalty

**The question.** Can we tell the age of a donor from thousands of sites, and which sites do we need?

**Why it matters.** There are **clocks** that read the age of a body from its DNA. They were made with the method of this lesson. It is used wherever there are more columns than samples and a prediction is wanted.

**The goal.** See ordinary regression fail on new samples, then hold it back with a penalty, and choose the size of the penalty.

## What you will learn

- Why a perfect fit can predict badly.
- What ridge, lasso and elastic net do.
- How cross-validation chooses the penalty.

## Data

**DNA methylation** of 37 blood samples: small chemical marks on the DNA, measured at 5,000 places, which we call sites. Values above zero mean that a site is mostly marked, values below that it is
mostly free. The age of each donor is known. The course also gives a list of the sites of a known clock, and we use 20 of them at first.

The lesson follows a chapter of [High dimensional statistics with R](https://carpentries-incubator.github.io/high-dimensional-stats-r/03-regression-regularisation.html), a course of the Carpentries Incubator,
and compares the numbers it prints with ours.

## Step: Why does ordinary regression fail?

We fit 20 sites to 25 samples. The mean squared error is 1.3, so the ages are off by about one year. For the 12 samples that were kept aside it is 223: off by 15 years.

The model has learned the 25 samples by heart, chance included. This is called **overfitting**.

## Step: What does a penalty do?

**Ridge** regression adds a price for large coefficients. The higher the price, called lambda, the closer they are pulled to 0. Each line of the first picture is a site.

With the best lambda the error for the new samples falls from 223 to 47: about 7 years instead of 15. Note that this lambda was chosen with the same 12 samples, so 47 is somewhat too good.

## Step: Can the model choose the sites itself?

The **lasso** has another price: the plain size of a coefficient, not its square. This makes many coefficients exactly 0. From right to left the penalty falls, and more and more of the 5,000 sites come in.

## Step: How large should the penalty be?

We have no other samples, so we take turns. The samples are split into ten parts. Each is predicted once by a model made from the other nine: **cross-validation**.

The error is least at lambda 0.32, with 32 sites. The bars show how unsure each error is. Within one bar's length the simplest model has lambda 1.81 and 19 sites, and many prefer it.

## Step: Is there something between the two?

The **elastic net** mixes both prices. When several sites say the same, the lasso picks one of them almost by chance, and the elastic net tends to keep them together. Here it keeps 52 sites. The large coefficients are smaller than those of the lasso.

## Step: Can smoking be told?

For a yes or no the same penalty is used with logistic regression. The best model has no site at all. It only knows that 7 of 37 smoke. That is an honest answer, and it fits what we saw in the last lesson.

## Step: How near are the coefficients that the course prints?

They belong to the smallest lambda of the path. The course has 44 sites there and we have 35.

The search for the coefficients goes in small steps, and a program has to decide when to stop. The course's program glmnet stops early, which is fast. Our program goes on until nothing changes. When glmnet is told to go on too, it gives our 35 sites, as the R program of this lesson shows. The nine others are left-overs with small coefficients.

For the same reason the error of ridge is 46.79 here and 46.77 in the course.

## Step: Are these the numbers of the course?

These four do not depend on when a search ends, and they agree. The course draws the ten parts at random, so its best lambda cannot be compared. Ours are fixed: samples 1, 11, 21 and 31 are in the first.

## Exercises

1. Which site enters the lasso first?
2. How many of the 5,000 sites does ridge keep?
3. How much of the variance of age does the lasso explain at lambda 1?

## Common mistakes

- **Judging a model by the samples it was made from.** They always look good.
- **Reading the chosen sites as causes.** Another 37 samples may well give other sites that predict just as well.
- **Forgetting the scale.** The penalty is only fair when all columns have the same scale. Our function and glmnet take care of that by themselves.
