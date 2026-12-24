# Where in the brain is this gene on?

**The question.** You lay a thin slice of brain on a glass slide that is covered with small spots, and each spot collects the RNA above it. Which genes are on in which part of the brain?

**Why it matters.** When you take a tissue apart into single cells, you lose where each cell sat. In a brain, place is much of the story: the layers of the cortex, the bulb for smells and the fluid-filled spaces all do different work.

**The goal.** You draw genes onto the picture of the slice, group the spots, find genes that depend on place, cut out the cortex, and join two slices.

## What you will learn

- What a spot is, and why it isn't a cell.
- Why some spots have many more counts than others.
- How groups made from genes alone turn out to be regions.
- Two ways to find genes that depend on place.
- How to work with a part of a slice, and with two slices together.

## Data

Two neighbouring slices of a mouse brain from 10x Genomics, measured with Visium: the front half and the back half, cut lengthwise. For each slice there is a table of counts, a picture of the stained tissue, and the place of every spot on it. A spot is 55 µm wide, so it holds RNA of several cells, usually 1 to 10.

## Step: Load a slice of brain and look at it.

The front slice has 2,695 spots under tissue. First look at how much RNA each spot gave:

![Counts of each spot](figures/depth.png)

![Counts on the slice](figures/depth-map.png)

With single cells, such differences are mostly chance. Here they follow the tissue: where nerve cells are few, as in the white matter, spots have fewer counts. So a step that forces all spots to the same total would wipe out some of the biology.

## Step: Make the spots comparable.

`sc.sctransform` models the counts of each gene by the depth of the spots, and keeps what the depth doesn't explain. Then you can draw genes on the slice:

![Two genes on the slice](figures/two-genes.png)

`Hpca` is a gene of nerve cells. `Ttr` belongs to the choroid plexus, the tissue that makes the brain's fluid, and it lights up in one small place.

The same gene looks different with other settings. On the left the dots are smaller, on the right weak spots are see-through, so that you can see the tissue below:

![One gene with smaller dots and with see-through dots](figures/sizes.png)

## Step: Group the spots.

These are the steps you know from single cells: components, neighbours, groups, a map. Nothing here knows where a spot lies.

![The spots grouped by their genes](figures/map.png)

Now put the 15 groups back on the slice:

![The groups on the slice](figures/tissue.png)

They form bands and patches, though the program never saw the picture. Groups 5 and 10 are the bulb for smells at the far left. Groups 2, 3, 4 and 6 lie in the cortex, one band below the other.

With many groups the colours get hard to tell apart. One picture for each group helps:

![Six groups, one at a time](figures/each-group.png)

## Step: Find genes that depend on place.

There are two ways.

**Compare two regions.** This is the usual test for markers, here of group 5 against group 7. `Calb2` leads the list:

![Three markers of a region](figures/markers.png)

**Ask without regions.** Moran's I tells how alike neighbouring spots are. It is near 1 when a gene comes in patches, and near 0 when it is spread by chance. You need no groups for it, so it also finds patterns that cross their borders:

![Six genes that depend most on place](figures/spatial-genes.png)

`Calb2` comes first here too, with 0.67.

## Step: Cut out the cortex.

You often want only one region. Here the cortex is cut out in two steps: keep six groups, then drop what lies on the wrong side of a line across the picture.

![The cortex alone, near and on the whole slice](figures/cortex.png)

Now the bands are clear. They are the layers of the cortex, from group 7 at the surface down to group 1.

## Step: Join two slices.

The back slice gets the same treatment on its own. Then both go into one table, with the genes that vary in both, and are grouped together:

![Both slices on one map](figures/both-map.png)

![The groups on both slices](figures/both-tissue.png)

![Two genes on both slices](figures/both-genes.png)

Some groups are on one slice only. This makes sense: the bulb for smells is at the front and the cerebellum at the back. `Plp1`, a gene of the cells that wrap nerve fibres, follows the white matter through both.

## Common mistakes

- **Calling a spot a cell.** A spot is a mixture. "Both genes are in this spot" doesn't mean that one cell has both.
- **Reading a low count as bad quality.** It may be the tissue.
- **Trusting colours alone.** Each gene has its own scale, so the same red can mean very different amounts.
- **Joining slices without a look at the parts.** If every group had spots of one slice only, the difference could come from the experiment.

## Exercises

1. Which group has the most counts in its middle spot, and how many are they?
2. How many spots of the front slice have no `Ttr` at all?
3. In the joined slices, how many groups have at least 95 % of their spots on one slice?
