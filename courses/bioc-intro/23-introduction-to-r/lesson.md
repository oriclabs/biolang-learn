# Introduction to R: values, vectors and random numbers

**The question.** Before an RNA-seq table, a program works with single values and short lists:
a weight, some molecule names, a few heights with gaps in them. How do you compute with them,
pick the ones you want, deal with the missing ones, and make sequences and random numbers that
come out the same every time?

**Why it matters.** Every later episode of the course is built from these moves. Random numbers
matter in particular: sampling, permutation tests and simulations all need them, and a seed is
what makes such an analysis repeatable.

**The goal.** Follow the course's "Introduction to R" episode step by step.

## What you will learn

- Arithmetic, names for values, and calling functions with their arguments.
- Lists of values: making them, adding to them, and how mixed types behave.
- Picking values by position, by a mask and by a test.
- Missing values, and how to leave them out.
- Sequences, repeated values, and seeded random numbers.

## Data

None: every value is typed in or drawn at random, as the course does.

## Step: Do arithmetic.

3 + 5 is 8 and 12 / 7 is 1.714286 to six decimals, in R and in BioLang.

## Step: Create objects.

A weight of 55 kg is 121 pounds; given a new value, 57.5 kg, the name holds the new one, and
the weight in pounds is 126.5. The course's quiz changes `mass` and `age` step by step: they end
as 95 and 102, and `mass_index` is 0.931373.

## Step: Call functions.

`round(3.14159)` is 3, and with a second argument, the number of decimals, 3.14. R lets you name
the arguments (`round(x = 3.14159, digits = 2)`); BioLang takes them in order.

## Step: Make vectors.

Four weights and three molecule names make two lists, of 4 and 3 values. Adding 30 in front and
90 at the end gives 30, 50, 60, 65, 82, 90.

## Step: See how types mix.

R's vector holds one type, so `c(1, 2, 3, "a")` turns every value into text, and
`c(1, 2, 3, TRUE, FALSE)` turns the true and false into 1 and 0. A BioLang list keeps each
value's own type: `typeof()` gives Int, Int, Int and Str for the first, and Int, Int, Int, Bool
and Bool for the second. Each SDK program hands its values to BioLang's `typeof()`, so every
language prints BioLang's names.

## Step: Pick values.

R counts from 1, BioLang from 0: R's `molecules[2]` is `molecules[1]`, rna. Picking positions
3 and 2 gives peptide and rna, and a position can be picked twice. R's `molecules[-1]` leaves out
the first value; in BioLang you keep the positions that are not left out. A mask of true and
false keeps 21, 39 and 54; the test `> 50` keeps 54 and 55; and `in` asks whether each molecule
is in a list: dna, rna and peptide are.

## Step: Compare text.

Text is compared letter by letter, so `"four" > "five"` is true: "o" comes after "i".

## Step: Name the values.

R's named vector, with names A to E, is a BioLang record, where each value is reached by its
name: `x.A` is 1 and `x.C` is 3.

## Step: Handle missing values.

The mean of 2, 4, 4, NA and 6 is missing in R unless `na.rm = TRUE` leaves the gap out; then it
is 4. BioLang's missing value is `nil`; you leave it out with a filter. Of the course's 21
heights, 2 are missing; the other 19 have a median of 64, and 6 are above 67.

## Step: Make sequences.

R's `numeric(3)` is three zeros, `rep()` repeats a list or each of its values, and `seq()`
counts up in steps: `seq(1, 20, by = 2)` is `range(1, 21, 2)` in BioLang, where the end is left
out. `seq(1, 20, length.out = 3)` spaces three numbers evenly: 1, 10.5 and 20.

## Step: Draw random numbers.

`set_seed()`, R's `set.seed()`, makes the draws the same every run: two shuffles of 1 to 10
after the same seed come out in the same order. BioLang's random number generator is not R's,
so the numbers differ from the course's. The SDK programs all draw from BioLang's, so every
language prints the same. R's `sample(1:5, 10, replace = TRUE)` draws ten values that may repeat;
in BioLang that is ten calls of `random_int(1, 5)`. A thousand draws from a normal
distribution with mean 0 and standard deviation 1 have a mean near 0 and a spread near 1. The
course draws their density curve, and that of a thousand draws with mean 100 and standard
deviation 5.

## Common mistakes

- **Counting from 1.** R's `x[2]` is `x[1]` in BioLang.
- **Forgetting the missing values.** A mean over a list with a gap fails in BioLang, and is
  `NA` in R. Leave the gaps out first, on purpose.
- **Comparing numbers as text.** `"10" < "9"` is true, as "1" comes before "9".
- **Expecting R's random numbers.** A seed repeats a generator's own numbers, not another
  generator's: compare what the draws show, not the draws.

## Your own data

1. Put your measurements in a list, and leave out the missing ones before computing.
2. Pick the values you need with a test.
3. Seed the random numbers before any sampling, so the analysis comes out the same again.

## Exercises

1. Of the heights 63, 69, 60, 65, 68, 61, 70, 61, 59, 64, 69, 63, 63, 72, 65, 64, 70, 63 and 65, how many are below 62?
2. Which numbers does R's seq(from = 2, to = 30, by = 7) give?
