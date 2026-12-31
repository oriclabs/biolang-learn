# Which mutations go together?

**The question.** Do some mutations occur in the same patients more often than chance would have it, and do others avoid each other?

**Why it matters.** Two changes that often occur together may help each other to make a tumour grow. Two that never do may have the same effect, so that one is enough.

**The goal.** Test all pairs of the 25 most frequent genes, and then look where in the protein the changes are.

## What you will learn

- How Fisher's exact test works with four counts.
- Why 300 tests need more care than one.
- What a hot spot is.

## Data

Mutations of 193 patients with **acute myeloid leukaemia**, a cancer of the blood, from The Cancer Genome Atlas. The file is in the MAF format:
a table with a row for each variant. It holds only variants of the tumour, not those a patient was born with. The lessons follow the [guide of maftools](https://bioconductor.org/packages/release/bioc/vignettes/maftools/inst/doc/maftools.html),
a widely used R package for the mutations of tumours, and compare the numbers it prints with ours.

## Step: Are two genes changed together by chance?

*ASXL1* is changed in 5 patients and *RUNX1* in 16. Four patients have both. By chance one would expect less than one.

**Fisher's exact test** asks how often chance alone gives a result at least as extreme. Here that is about 1 in 6,500.

## Step: What about all pairs of 25 genes?

25 genes make 300 pairs. If no gene had to do with another, up to 15 of them would still have a p-value below 0.05. We find 16. So most of these may well be chance.

**Adjusting** the p-values takes the number of tests into account. Three pairs remain: *ASXL1* with *RUNX1*, *IDH2* with *RUNX1*, and *ASXL1* with *IDH2*.

The guide shows other adjusted values, such as 0.0036 for the first pair where we have 0.040. They were adjusted together with each gene paired with itself, whose p-values are
almost 0. We adjust for the 300 real pairs. The p-values themselves are the same.

In the picture red pairs occur together and blue ones apart. *FLT3* and *TP53* never occur together.

## Step: Do the changes hit the same place of the protein?

A gene that is simply broken can be hit anywhere. A gene that gets a **new ability** is hit at one spot. 27 of the 54 variants of *DNMT3A* are at place 882, all 18 of *IDH1* are at 132,
and 17 of 20 of *IDH2* at 140.

Such **hot spots** are a strong sign that a mutation matters. There are medicines against the changed IDH1 and IDH2.

## Step: Why do the odds ratios differ a little?

The odds ratio of Fisher's test is found by a search. R ends it early, and prints 55.2155 for the first pair. The exact value is 55.2323, which BioLang and SciPy give.
The difference is at most 0.05 percent.

## Step: Are these the numbers of the maftools guide?

## Exercises

1. In how many patients are *FLT3*, *NPM1* and *DNMT3A* all changed?
2. Do *IDH1* and *IDH2* occur together? What does the p-value say?
3. How many of the 300 pairs would you expect below 0.05 if no two genes had anything to do with each other?

## Common mistakes

- **Reading "never together" as proof.** Two rare genes seldom meet, even when nothing keeps them apart.
- **Testing many pairs and reporting the best one.** Say how many you tested.
- **Forgetting the patients with neither change.** They are most of the evidence.
