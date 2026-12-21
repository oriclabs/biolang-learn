# Objects, types and vectors

**The question.** Before any table of variant calls, a program holds single values: a gene's
name, a chromosome, a position. How do you name such values, find out what kind each is, and
keep several of them together, so you can pick the ones you want?

**Why it matters.** Every later step of the course, from reading a table to drawing a plot,
is built from these few moves: name a value, know its type, pick values by position or by a
test, and spot the missing ones.

**The goal.** Follow the course's first R episode step by step: name values, find their types,
do arithmetic, and work with lists of SNP names, chromosomes and positions.

## What you will learn

- How to give a value a name, and give the name a new value.
- What types values have: text, numbers and true or false.
- How to make a list, pick values from it by position or by a test, and add or remove values.
- What a missing value is, and how to find one.
- How to keep related lists together under names.

## Data

None: every value is typed in, as the course does. The SNPs are four well-known human ones
(rs53576 in OXTR, rs1815739 in ACTN3, rs6152 in AR, rs1799971 in OPRM1), with their
chromosomes and positions.

## Step: Create objects.

R names a value with `<-`; BioLang uses `let`, Python and most other languages `=`. The
course names the human chromosome count, a gene name and an address, then computes the diploid
number from the first: 46. Giving `gene_name` a new value, `tp53`, replaces `pten`. (The
course then deletes the name with `rm()`. BioLang has no deleting of names: a name lives until
its block ends.)

## Step: Find the type of an object.

R's `mode()`, `class()` and `typeof()` say what kind a value is: `character`, `numeric` or
`logical`. BioLang's `typeof()` gives `Str`, `Float`, `Str` and `Bool` for the course's four
values. `"1001701"` is text, not a number, because it is in quotes. Each SDK program hands its
values to BioLang's `typeof()`, so every language prints BioLang's names.

## Step: Do arithmetic.

The golden ratio, (1 + √5) / 2, is 1.618034 to six decimals and 1.618 rounded to three. R and
BioLang both write powers with `**` (R also with `^`).

## Step: Make vectors.

R's vector, made with `c()`, holds values of one type. A BioLang list, written `[ ... ]`,
plays its part: four gene names, four SNP IDs, four chromosomes and four positions.

## Step: Pick values by their position.

The one difference that catches everyone: R counts from 1, BioLang, Python and the other
languages from 0. R's `snps[3]` is `snps[2]` here: rs6152. R's `snps[1:3]` is `snps[0..3]` in
BioLang, where the end is left out.

## Step: Add and remove values.

Joining two lists adds values: CYP1A1 and APOA5. R's `snp_genes[-6]` leaves out the sixth
value; in BioLang you keep the first five. When R puts a value at position 7 of a list of
five, it fills position 6 with `NA`, R's missing value. BioLang's missing value is `nil`; the
programs print it as `NA`, so all of them print the same.

## Step: Pick values by a test.

A test on each value gives true or false, and keeping the values whose test is true picks
them: only rs1799971, at 154,039,662, lies above 100 Mb. R's `which()` gives its position, 4,
counted from 1.

## Step: Find missing values and members.

`is.na()` in R, `== nil` in BioLang, finds the gap at position 6. `%in%` in R and `in` in
BioLang ask whether a value is in a list: ACTN3 and APOA5 are, `actn3` is not, as case matters.

## Step: Grow the vectors together.

The course adds a fifth SNP, rs662799 on chromosome 11 at 116,792,991, to each list, drops
CYP1A1 and adds two missing values to the gene list. Then it joins the first value of each
list. R turns the mix into text: `"8762685"` comes back in quotes. A BioLang list keeps each
value's own type, so the position stays a number.

## Step: Keep related vectors together.

R's named list, `list(genes = ..., position = ...)`, is a BioLang record, `{genes: ...,
position: ...}`. Each part is reached by its name: `snp_data.position` in BioLang,
`snp_data$position` in R. (`refference_snp` is spelt as the course spells it.)

## Common mistakes

- **Counting from 1.** `snps[3]` in BioLang is the fourth value, not the third.
- **Numbers in quotes.** `"1001701"` cannot be added to or compared as a number until it is
  turned into one (`int("1001701")`).
- **Testing for a missing value with the wrong test.** In R, `x == NA` is always `NA`: use
  `is.na(x)`. In BioLang, `x == nil` works.

## Your own data

1. Put your own gene names, SNP IDs and positions in lists.
2. Pick the SNPs in a region with a test on their positions.
3. Keep them together in a record, so each part has a name.

## Exercises

1. How many letters do the six gene names OXTR, ACTN3, AR, OPRM1, CYP1A1 and APOA5 have in all?
2. Which of the SNPs rs53576, rs1815739, rs6152 and rs1799971 lie above 60 Mb?
