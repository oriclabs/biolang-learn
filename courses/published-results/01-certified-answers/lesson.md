# Can you trust the numbers a program prints?

**The question.** Two programs give two answers for the same data. Which one is right, and how
would you know?

**Why it matters.** A computer keeps about 16 digits of a number. Most of the time that is plenty.
With large values, columns that nearly repeat each other, or steep curves, a correct formula can
still lose most of them, and the program prints a wrong number without a warning.

**The goal.** Compute five well-known hard cases, and count how many digits agree with answers that
the US National Institute of Standards and Technology (NIST) has certified.

## What you will learn

- What a certified result is, and how to use one to test software.
- Why a formula from a textbook can give a negative variance.
- How to count the digits that are right.
- What to do with your own data so that fewer digits are lost.

## Data

Five of NIST's Statistical Reference Datasets. NIST computed the answers with far more
digits than a computer normally keeps, and published them rounded to 15 or fewer. Each file has the description, the certified values and then
the data, from line 61 on.

| File | What it holds | What is hard about it |
|---|---|---|
| `NumAcc4.dat` | 1,001 made-up values | they differ only in the ninth digit |
| `SmLs09.dat` | 18,009 made-up values in nine groups | the first 13 digits are the same in all |
| `Longley.dat` | 16 years of the US economy | the columns rise together |
| `Filip.dat` | 82 measured points | a curve of the tenth degree |
| `Misra1a.dat` | 14 measurements from dental research | the answer must be searched for |

## Step: How do you test a program that computes?

Give it data for which the answer is known. An answer from another program is not enough, because
both can use the same weak formula. That is why NIST worked these out with far more digits than any
statistics program uses. Here the files are read, and the 60 lines before the data are skipped.

## Step: Can a mean and a spread go wrong?

The values are 10000000.2, 10000000.1, 10000000.3 and so on. A textbook gives a short formula for the
variance: add up the squares, take off *n* times the squared mean, divide by *n* - 1. The squares are
near 10¹⁴ and there are a thousand of them. What differs lies behind the last digit that is kept.
The formula gives **-0.032** here, and a variance can never be negative. R adds up in another way,
and gets 0.016 from the same formula, which is just as wrong and looks more likely.

The certified variance is 0.01. `variance()` takes the mean off each value first and finds it, to
eight digits. More is not possible, since 10000000.1 itself is stored with a small error.

## Step: Do nine groups differ when the first thirteen digits are the same?

An analysis of variance compares the spread between groups with the spread inside them. All values
lie near 1000000000000.4. The certified *F* is 2001. BioLang finds 2001.13: four digits, which is
all that is left in the stored values.

R's `lm` gives 687 for the same file, with a warning. If 10¹² is taken off every value first, R finds
2001.13 as well. That is worth remembering: **taking a constant off all values does not change
the answer, and keeps digits**.

## Step: What if the columns say almost the same?

Longley's table of 1967 is a classic. Prices, national product, population and the year all rise
together, so it is hard to say which of them goes with employment. Longley showed that programs
of his time gave quite different answers for it. Today's methods get ten or more.

Look at the result too: the effect of prices is 15 with a standard error of 85. The number is
computed well, and still says little. Exact arithmetic does not make the data tell more.

## Step: How far does a curve of the tenth degree go?

The points of `Filip.dat` are fitted with *x*, *x*², up to *x*¹⁰. With *x* near -9 the last column
reaches billions, and the columns are almost copies of each other. BioLang gets seven digits right.

R's `lm` drops the tenth power by default and reports `NA`, which is the careful choice. It gives the
certified answer when it is told to be less careful (`tol = 1e-12`). numpy's `lstsq` cuts off what it
takes for noise and prints a number with the wrong sign. The Python program therefore divides each
column by its length first.

![The measured points and the fitted curve of the tenth degree](filip.svg)

## Step: What if there is no formula for the answer?

The last model has the form *y* = *b1* (1 - e^(-*b2* *x*)). Nothing can be solved directly: the
program starts from a guess and improves it step by step. NIST gives two starting points. From the
harder one, 500 and 0.0001, all three programs arrive at the certified values.

How many digits come out depends on when the program stops searching. That is a setting, not a
mistake.

## Step: How many digits are right?

The number of digits that agree is -log₁₀ of the relative difference. The table lists them. Three
digits are plenty for a figure in a paper. A result with none is wrong, whatever is printed behind
the point.

## What did we learn?

- Test with certified answers, not only with a second program.
- Large values that differ little lose digits. Take a constant off first.
- Columns that repeat each other make coefficients uncertain, also when the arithmetic is right.
- A warning or an `NA` is better than a wrong number without one.
- All 58 datasets of NIST with BioLang's results are on the
  [conformance page](https://conformance.biolang.dev/).
