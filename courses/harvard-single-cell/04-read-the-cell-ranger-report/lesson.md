# Read Cell Ranger's report

**The question.** Before you spend a week on the analysis: did the experiment work?

**Why it matters.** Cell Ranger, the program that counts the molecules, writes a report for each sample. A few of its numbers tell you whether the sequencing, the genome or the cells
went wrong. That is cheaper to learn today than after the analysis.

**The goal.** Follow the fourth lesson of Harvard's single-cell course: read the numbers of both samples, compare them with the usual limits, and draw two figures from them.

## What you will learn

- Which numbers of the report to look at first.
- What they mean when they are low.
- How to read the curve that parts cells from empty droplets.

## Data

| File | What it holds |
|---|---|
| `ctrl_metrics_summary.csv`, `stim_metrics_summary.csv` | Cell Ranger's numbers for the untreated and the treated sample |
| `ctrl_raw_feature_bc_matrix`, `stim_raw_feature_bc_matrix` | the counts of all barcodes |

## How the files were made

Cell Ranger is free, but it needs a large computer: 64 GB of memory and some hours for each sample. Many sequencing facilities run it for you. This is the command, and **you don't need to run it**:

```bash
cellranger count --id=ctrl --fastqs=/path/to/fastq --transcriptome=/path/to/reference --localcores=16 --localmem=64
```

It writes a folder `outs`. In it are the count tables, the numbers used here, and `web_summary.html`, a page with the same numbers and some pictures. Always open that page once.

## Step: Read the two reports.

The numbers are written for people, such as `"15,338"` and `99.7%`. Take out the commas and the percent signs, and they become numbers.

## Step: Compare them with the usual limits.

| Number | Usual limit | If it is low |
|---|---|---|
| Estimated Number of Cells | 500 | too few cells were loaded, or many died |
| Mean Reads per Cell | 20,000 | sequence more, or load fewer cells |
| Valid Barcodes | 75% | the sequencing went wrong, or the wrong kit was named |
| Q30 Bases | 75% | many bases are read wrongly |
| Reads Mapped to Genome | 85% | the wrong genome, or other organisms in the sample |

Our samples have two weak points. They have only about 10,000 reads for each cell, so genes with few molecules will often be missed. And fewer than 70% of the bases in the
barcodes are of high quality. Yet over 99% of the barcodes are valid, so the errors could be repaired.

These samples were made with an early kit. The limits are a help, not a law. The median number of genes per cell has no general limit, because it depends on the kind of cell.

## Step: See where the reads fall.

![Where the reads fall in the genome](figures/regions.svg)

Most reads should lie in **exons**, the parts of a gene that stay in the finished RNA. About 80% do. Many reads in **introns** are normal if you took only the nuclei of
cells, where the RNA is not finished yet. Many reads between the genes point to leftover DNA.

## Step: Rank the barcodes.

Put the barcodes in order, the one with the most molecules first, and draw how many each has. Both axes are on a log scale.

![The barcodes by their number of molecules](figures/ranks.svg)

Read it from the left. First comes a gentle slope: the cells. Then the curve falls off a cliff at about 15,000 barcodes. After it come the empty droplets, with a few loose
molecules each. The steep cliff is a good sign.

- **Two cliffs** mean two kinds of cells of very different size.
- **A round curve without a cliff** means that cells and empty droplets can't be told apart. Often many cells had burst.
- **A clear cliff, but far to the left,** means that there are few cells. Perhaps the machine was clogged.

## Common mistakes

- **Reading only the number of cells.** A sample of broken cells can have plenty.
- **Comparing with limits for another kit.** Newer kits find more genes in each cell.
- **Throwing a sample away for one number.** Look at the whole report first.

## Exercises

1. How many reads would the untreated sample need to reach 20,000 for each of its cells? Compare that with the reads it has.
2. Which share of the reads of the treated sample lies in none of the three regions?
3. Which sample has the droplet with the most molecules?
