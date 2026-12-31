# Do mutations change survival?

**The question.** Do patients with a certain mutation live less long than others?

**Why it matters.** Doctors use such results to decide who needs a stronger treatment. A result that is only chance could harm people.

**The goal.** Compare the survival of patients with and without a changed *DNMT3A*, and then search pairs of genes, with the care that a search needs.

## What you will learn

- How to compare two groups when some patients are still alive.
- What a hazard ratio says.
- Why the median time needs a survival curve.

## Data

Mutations of 193 patients with **acute myeloid leukaemia**, a cancer of the blood, from The Cancer Genome Atlas. The file is in the MAF format:
a table with a row for each variant. It holds only variants of the tumour, not those a patient was born with. A second table holds the days of follow-up for each patient, and whether
the patient died. The lessons follow the [guide of maftools](https://bioconductor.org/packages/release/bioc/vignettes/maftools/inst/doc/maftools.html),
a widely used R package for the mutations of tumours, and compare the numbers it prints with ours.

## Step: Who was followed, and for how long?

182 of the 193 patients have a time. 117 of them died. The other 65 were alive when last seen. We know only that they lived **at least** that long.

## Step: Do patients with a changed DNMT3A live as long?

No. With the change, half of the patients had died after 275 days, and without it after 577. The **hazard ratio** of 2 means that at any time the risk of dying is twice as high.

The p-value of the log-rank test is 0.0007.

## Step: What about two changes in the same patient?

There are 190 pairs of the 20 most frequent genes. Only 11 are found together in at least 5 patients, so only these can be tested.

The pair *DNMT3A* and *FLT3* has the smallest p-value, and it holds after adjusting for 11 tests. The next, *DNMT3A* and *SMC3*, is just below 0.05 by itself, and no longer after adjusting.

## Step: How do patients with both FLT3 and DNMT3A fare?

Badly: half of them had died after 243 days. But there are only 18, and the band around the curve is wide.

This does not show that the two changes are worse **together**. *DNMT3A* alone already shortens survival. That needs a model with both genes.

## Step: Is the median time of the guide the same?

The guide prints 245 and 396 days for *DNMT3A*. That is the middle of all times in the table, whether a patient died on that day or was only last seen then. The curve
gives 275 and 577 days, because it knows that patients who were still alive lived longer.

Both are right for what they say. For the question "how long do patients live?" take the curve. The p-values and hazard ratios are the same in both.

## Step: Are these the numbers of the maftools guide?

## Exercises

1. How do patients with a changed *TP53* fare?
2. And those with a changed *FLT3*, whatever else they have?
3. Compare the type M3 with all others. What is the hazard ratio?

## Common mistakes

- **Leaving out patients who are still alive.** They carry the good news.
- **Searching groups until one is significant.** Adjust for all you tried, and check the result in other patients.
- **Reading a cause into it.** Patients with a mutation may differ in age or treatment, too.
