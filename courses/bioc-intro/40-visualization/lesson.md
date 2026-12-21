# Data visualisation: ggplot2's layers, in every language

**The question.** The course's table holds the counts of 1,474 mouse genes in 22 samples of
cerebellum and spinal cord, 0, 4 and 8 days after influenza infection (Blackmore and others,
2017). How are the counts spread? Which genes change by day 4 and by day 8? Do the samples
look alike? Which genes rise most over time, in females and males?

**Why it matters.** A plot answers these faster than any table, and the same few layers
(points, bars, boxes, lines, panels) answer most of them. ggplot2 builds a plot from such
layers; BioLang's `layered_plot()` takes the same layers as a list.

**The goal.** Draw every figure of the course's ggplot2 episode, step by step.

## What you will learn

- How to draw histograms, and why counts are drawn on a log scale.
- How to compare two changes in a scatter plot, with colour, transparency and hexagons.
- How to compare samples with boxplots and violins.
- How to draw lines over time, one per group, in panels with their own scales.
- How to set titles, text, colours, the legend and the grid.
- How to put several plots into one figure, and how R's base graphics paint layer on layer.

## Data

| File | What it holds |
|---|---|
| `rnaseq.csv` | 32,428 rows: 1,474 genes in 22 samples, with each sample's sex, infection, day and tissue and each gene's type and chromosome |

## Step: Read the table.

32,428 rows.

## Step: Draw histograms.

A histogram counts the values in bins: ggplot uses 30 unless told `bins` or `binwidth`.
Counts run from 0 to 102,790, and almost all are small, so the first bin holds nearly all of
them.

## Step: Transform the expression.

`log2(count + 1)` spreads the counts out and keeps zeros at zero; the histogram of it has a
clear peak. A log10 axis does much the same, but has no place for the 507 zero counts, which
ggplot leaves out with a warning.

## Step: Compare fold changes in a scatter plot.

For each gene, the mean log expression on day 0, 4 and 8; the change by day 4 goes across and
the change by day 8 up. With 1,474 points, transparency (`alpha`) shows where they pile up.
Colouring by gene type shows the protein-coding genes are most of them. On the diagonal, a gene
changed as much by day 4 as by day 8; 681 genes lie above it, rising more by day 8. Hexagons
count the genes in each small area.

## Step: Compare the samples.

Every gene's log expression in each sample, as points, then as boxplots: the boxes show the
median and the middle half. Points jittered sideways and drawn under see-through boxes show
both. The sample names are turned upright to fit. Colouring by day as a number gives shades of
blue; as a category (`as.factor(time)` in R), three distinct colours. Violins show the shape of
each spread. The medians run from 8.85 (GSM2545341) to 9.34 (GSM2545352): the samples look
alike.

## Step: Draw lines over time.

The ten genes that rose most from day 0 to day 8 are Aipl1, Chil3, Gbp4, Acr, Plin4, Slc17a9,
Bst1, Tssk5, Gpx3 and Tac4. Their mean on each day makes 30 rows. A line layer without groups
runs through every point in order of day, which means nothing; `group` (`aes(group = gene)`)
draws one line per gene, and colour does too, with a legend.

## Step: Split into panels.

`facet_by` draws one panel per gene. With the same y scale for all, the flat genes hide the
shape of the others; `facet_scales: "free_y"` gives each panel its own. Split by sex as well,
each panel has a line for females and one for males. A white background without grid lines
(`theme_bw()` and no panel grid) is plainer. Mean log expression by day on each of the 21
chromosomes, and the ten genes with females and males in rows or columns
(`facet_grid()`), are drawn the same way.

## Step: Name the axes and set the text.

A title and axis names say what is drawn. `base_size` sets the size of all text, as
`theme(text = element_text(size = 16))` does; tick colour, grid colour and the legend's place
make a theme of their own, which can be kept and added to other plots.

## Step: Change the lines and colours.

Thicker lines, a legend named Gender with labels F and M, the Dark2 colours of ColorBrewer, or
colours set by hand: each changes how the plot looks, not what it shows.

## Step: Put plots together.

Genes per chromosome, on a log scale (chromosome 1 has 542 of the 1,474 genes, Y only 5), and
log expression by day for females and males: patchwork puts them side by side with `+`, one
above the other with `/`, and in any arrangement; `plot_grid()` does it here with `columns` or
a `layout` of letters. gridExtra's `grid.arrange()` does the same in R.

## Step: Draw with base graphics.

R's own plotting functions paint on the page layer by layer: `plot(1:20)` draws points,
`abline(h = 10)` a red line on top, `rect(5, 5, 15, 15)` a rectangle on top of both. The same
functions take different things: `boxplot()` of numbers draws one box, of a matrix one per
column; `hist()` picks its breaks with Sturges' rule.

## Step: Save the summaries.

The fold changes and the sample medians are saved as CSV files.

## Common mistakes

- **Counts on a straight axis.** A few large counts squeeze the rest into one bar; take the log
  first, and add 1 so that zeros stay.
- **Lines without groups.** A line layer joins rows in order of x; without a group per gene, it
  zigzags through all of them.
- **One y scale for very different panels.** Free the scales when the panels' ranges differ
  and the shapes matter more than the levels.

## Your own data

1. Draw the log counts of each sample as boxplots to check the samples look alike.
2. Draw the change of each gene between two conditions against another change, with the
   diagonal.
3. Draw the genes you care about over time, one panel each, with free y scales.

## Exercises

1. How many genes more than doubled from day 0 to day 8 (a change in mean log2 expression
   above 1)?
2. On which chromosome does mean log expression rise most from day 0 to day 8?
