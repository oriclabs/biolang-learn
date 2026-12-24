# Whose cell is this?

**The question.** You put cells of eight people into one tube and sequence them together. How do you find out afterwards which cell came from whom?

**Why it matters.** One run for eight samples costs far less than eight runs, and all samples are treated alike. It also shows you doublets: two cells caught in one drop, which look like one strange cell.

**The goal.** You read the tag of each cell, give it back to its donor, and take out the doublets.

## What you will learn

- What a hashtag is in a single-cell experiment.
- How a cut-off for each tag comes from the data.
- How to tell single cells, doublets and cells without a tag apart.
- How to check the calls before you trust them.

## Data

Two experiments of Stoeckius and others (2018). In the first, blood cells of eight donors were mixed. In the second, twelve samples of four cell lines were mixed. Before mixing, each sample got antibodies that stick to nearly every cell and carry a short DNA barcode: the hashtag. So each cell has counts of its genes and counts of the tags.

## Step: Load the cells of eight donors and their tags.

There are 27,017 genes and 8 tags in 15,583 cells. Tag counts are normalized for each tag over all cells, with the centred log-ratio (CLR). This puts strong and weak tags on one scale.

## Step: Give each cell back to its donor.

Every cell has a few counts of every tag, because loose antibodies float in the mixture. `sc.demux_hashtags` needs to know where this background ends:

1. It puts the cells into nine groups by their tags, one more than there are tags.
2. For each tag it takes the group with the lowest average. These cells don't carry the tag.
3. It fits a negative binomial distribution to their counts, and puts the cut-off at its 99 % point.

A cell above one cut-off is a **singlet**, above two or more a **doublet**, above none a **negative**.

The cut-offs run from 55 counts for `HTO-A` to 428 for `HTO-G`, so one number for all tags would fail. The result: 12,727 singlets, 2,545 doublets and 311 negatives.

## Step: Check the calls.

Cells sorted by their strongest tag should have a lot of this tag, and the others little:

![Two tags in the cells of each donor](figures/ridges.png)

Two tags against each other should shut each other out:

![Two tags against each other](figures/two-tags.png)

Most cells lie along one of the axes. The few with much of both are doublets.

There is a check that doesn't use the tags at all. Two cells hold more RNA than one:

![RNA counts by kind of cell](figures/counts.png)

Doublets have a median of 932 counts, singlets 526 and negatives 355.

## Step: Draw a map of the tags.

This t-SNE map uses only the eight tags:

![A map of the tags](figures/tag-map.png)

The eight big islands are the donors. The small ones are the pairs of donors, so nearly all of them are doublets.

The heatmap shows the same for 5,000 cells. Each block is one donor, and to the right come the doublets with two tags each:

![Tags of 5,000 cells](figures/tag-heatmap.png)

## Step: Group the single cells by their genes.

Now the tags have done their work. You keep the singlets and go on as usual with their genes:

![Single cells by their genes, coloured by donor](figures/donors.png)

The islands are types of cell. Every donor is in every group, so the groups are not made by the donor.

## Step: Do it with twelve samples of four cell lines.

The same steps work with twelve tags: three for each of the lines HEK, K562, KG1 and THP1.

![Four tags in each sample](figures/lines-ridges.png)

![Tags of the twelve samples](figures/lines-heatmap.png)

Of 8,193 cells, 6,489 are singlets, 1,465 doublets and 239 negatives. A map made from the genes shows four big islands, one for each line, and each holds the three samples of its line:

![The twelve samples by their genes](figures/lines-map.png)

The genes never saw the tags, and yet they agree.

## Common mistakes

- **Using one cut-off for all tags.** Antibodies don't stick equally well.
- **Thinking all doublets are found.** Two cells of the same donor carry the same tag. They stay among the singlets.
- **Throwing negatives away without a look.** If there are many, the staining or the cut-off may be wrong.

## Exercises

1. Put the cut-offs at the 95 % point instead of 99 %. How many doublets do you get?
2. Which pair of tags is met most often among the doublets of the first experiment?
3. In the second experiment, how many doublets have both tags from the same cell line?
