# One report for all samples: MultiQC

**The question.** Four tools have looked at six samples. That makes 24 reports. Is there a sample that doesn't belong?

**Why it matters.** One number says little on its own. The same number for every sample, side by side, shows the odd one out at once. Finding it later, in the middle of your results, costs far more.

**The goal.** Follow the MultiQC lesson of Harvard's bulk RNA-seq course. Gather all the results in one report, take its numbers out, and compare them with the course's own report of all 273 million reads.

## What you will learn

- How MultiQC gathers the results of many tools.
- Which numbers to look at first, and what good ones are.
- How to take a table out of a web page.

## Before you start

The tools run in containers. Install [Docker](https://docs.docker.com/get-docker/) or [Podman](https://podman.io/) and start it. Give it at least 3.5 GB of memory and 5 GB of disk.

## Data

| File | What it holds |
|---|---|
| `unix_lesson.zip` | The course's files: reads of six samples, chromosome 1 and its genes. 169 MB, and 613 MB unpacked |
| `full_report.zip` | The course's MultiQC report of all the reads of eight samples, as a web page |

## Step: Unpack the reads and the genome.

The same files as in the last three lessons.

## Step: Run the four tools on every sample.

This repeats lessons 2 to 4 for all six samples. One thing is new: `gffread` cuts the transcripts out of the genome in one line. Lesson 3 did it by hand, to show what happens.

## Step: Gather everything with MultiQC.

MultiQC searches a folder for files it knows, from more than a hundred tools. It writes a web page, `multiqc/report.html`. Open it in a browser: every figure can be zoomed, and samples can be coloured or hidden.

It takes the sample's name from the file's name. FastQC's files are called `Irrel_kd_1.subset`, and those of the others `Irrel_kd_1`. That would give every sample two rows. The small settings file tells MultiQC to cut off `.subset`.

The folder `report_data` holds the same numbers as plain tables. We use those.

## Step: Put the samples side by side.

| Number | From | What to look for |
|---|---|---|
| Reads | FastQC | About the same in every sample |
| Duplicates, % | FastQC | About the same in every sample. RNA-seq always has many |
| GC, % | FastQC | The same in every sample |
| One place, % | STAR | At least 75. Below 60, find out why |
| Mapped, % | Salmon | The one that counts, since these are the reads you go on with |
| 5'-3' bias | Qualimap | Near 1. Close to 0.5 or 2, look further |

![Percent of reads placed by STAR and by Salmon, in the small files](figures/small.svg)

The Mov10 samples stand out in every number: fewer reads placed, more duplicates, and a GC of 47% instead of 44%. All three do so together, so this is no accident with one sample. It's the added mouse gene. On chromosome 1 alone, it supplies about a quarter of the reads.

## Step: Read the course's report of all the reads.

The course made its report from all the reads, on the whole genome. The report is a web page, but a table in a page is just text between marks. We cut out the first table and take the number from every cell.

![Percent of reads placed by STAR and by Salmon, all reads](figures/full.svg)

With all the reads the pattern is the same, but weaker, because the added gene is now one of thousands. Salmon places more here than in our files, as the course gave it all human transcripts from Ensembl. Ours are only those in a shorter list.

There are two more samples, `Mov10_kd_2` and `Mov10_kd_3`. In these, the cell's own Mov10 gene was turned down. One number is missing: the bias of `Mov10_oe_3`. Leave it empty, and never fill in a zero.

## Step: Judge every sample.

A rule in a program is the same for every sample, and you decide on it before you see the numbers. These are the course's rules: at least 75% in one place, over 60% in exons, less than 30% between genes, and a bias between 0.5 and 2.

All six pass. But rules find only what you thought of. No rule here says a word about the mouse gene, and the figure shows it at once. Use both.

## Step: Look for contamination and bias.

![Where the reads of each sample fall](figures/origin.svg)

Reads between genes are 10 to 12% in all samples, far from the 30% that would mean DNA.

![Coverage along the genes, for each sample](figures/coverage.svg)

The sharp peaks are in the same places in all three Mov10 samples, and the controls don't have most of them. Chance would put them somewhere else each time. Three samples that agree are worth more than one deep one.

MultiQC draws one more figure, Salmon's fragment lengths. It means something only for paired reads. For single reads like these, Salmon assumes a length, and it's the same for every sample.

## Common mistakes

- **Reading only the averages.** Look for the sample that is different.
- **Dropping a sample because of one number.** First find the reason. Here, that would have cost you all the Mov10 samples.
- **Two rows for one sample.** The tools gave it different names. Use the settings file.
- **Comparing with rules for another species.** 75% holds for a good genome such as human or mouse.

## Your own data

Point MultiQC at the folder that holds all your results. It costs a minute, and the report belongs with your analysis, next to the versions of the tools.

## Exercises

These need only the course's report, so they run in seconds.

1. How many million reads does the whole experiment have?
2. Do samples with more reads have more duplicates? Give the correlation.
3. By how many points are the `Mov10_oe` samples lower than the others, on average, for Salmon and for STAR? Why does Salmon lose more?
