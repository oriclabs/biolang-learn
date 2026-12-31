# Charts from your files

**The question.** A table of 100,000 depths says little. How do you see it, without opening another
program?

**Why it matters.** Gaps, odd shapes and mixed-up samples are seen in a chart at once and are easily
missed in numbers.

**The goal.** Draw the depth of a region, the lengths of the fragments and a table of your own,
change the look, and put charts together.

## What you will learn

- How `plot` reads what other commands write.
- How to choose a chart and name its columns.
- How to write SVG, PNG or PDF.

The original programs have no such command, so they make the tables here and BioToolX draws them.

## Data

Small public test files of the nf-core project, from the 1000 Genomes Project.

| File | What it holds |
|---|---|
| `HG00349.bam`, `HG00350.bam`, `HG00351.bam`, `HG00358.bam` | reads of four people, 100,000 bases of chromosome 20 |

## Step: What does a chart need?

`plot depth` knows what `samtools depth` writes, so no column has to be named. `biotoolx plot inputs`
lists all outputs it knows. The end of the file name decides the format; without `-o`, the chart
appears in the terminal.

## Step: How far apart are the two ends of a pair?

`samtools stats` holds this table among many others, and `plot insert-sizes` finds it. One
hill is what you want to see. A second one, or a peak at the length of the reads, tells of a problem
when the DNA was prepared.

## Step: How do I draw a table of my own?

Any table with names in its first line will do. `label=person` and `value=depth` tell which columns
to use.

## Step: How do I change how it looks?

There are 33 themes, among them `ggplot` and `matplotlib`. `biotoolx plot help bar` lists the columns
and options of a chart, and `biotoolx plot list` all charts.

## Step: How do several charts go into one figure?

`plot figure` takes each chart as KIND:FILE and puts them side by side, ready for a paper.
