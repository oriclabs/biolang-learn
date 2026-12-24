# Two samples, one map

**The question.** Which cells of a treated sample are the same type as which cells of an untreated one, and what did the treatment change in each type?

**Why it matters.** A strong treatment changes every cell. Grouped as they are, cells fall apart by treatment and not by type, and nothing can be compared.

**The goal.** You see the problem on a map, solve it by integration, and then compare each type of cell with itself, before and after interferon.

## What you will learn

- How to tell that a map shows samples and not types of cells.
- What integration does, and what it leaves alone.
- How to find markers that hold in both conditions.
- How to see what a treatment changes in one type of cell.

## Data

The same blood cells as in the lesson before: half of each sample was treated with interferon beta (Kang and others, 2018). There are 13,999 cells: 6,548 untreated (`CTRL`) and 7,451 treated (`STIM`).

## Step: Load the cells of two conditions.

The cells come with their types, named by the authors of the data. We use those names to judge the maps.

## Step: Group the cells without bringing the conditions together.

First everything as usual: variable genes, components, groups, map. One thing is new. The variable genes are chosen within each sample and then combined, so that a gene is not picked only because the samples differ.

![Without integration](figures/apart.png)

On the left, the two colours hardly touch. On the right, there are 26 groups, and in 20 of them at least nine of ten cells come from one condition. The monocytes, for example, form separate groups for treated and untreated cells. The map answers the wrong question.

## Step: Bring the conditions together.

Integration looks for pairs of cells, one from each sample, that are each other's nearest neighbours: **anchors**. They are taken for the same type in two states. The anchors tell how far to move the cells of one sample towards the other.

Only the components are moved. The expression of the genes stays as it was measured.

![With integration](figures/together.png)

Now there are 18 groups, and each holds cells of both conditions. The named types on the right lie in one place each. The same map, one condition at a time:

![One map for each condition](figures/side-by-side.png)

The islands are the same on both sides. That is the sign to look for: no type of cell exists in one condition only.

## Step: Find markers that hold in both conditions.

A marker of a type should not depend on the treatment. So each gene is tested twice, among the untreated and among the treated cells, and the larger of the two p-values counts. For natural killer (NK) cells, `GNLY` and `NKG7` lead the list, as expected.

The plot shows known markers for all types. Blue are the untreated cells, red the treated ones. A larger dot means more cells with the gene, a stronger colour a higher level:

![Markers in both conditions](figures/dots.png)

Each type has its own markers, and they appear in both colours.

## Step: See what the treatment changes in each type.

Now the comparison that integration was for. We add up the cells of each type and condition, and plot treated against untreated:

![Before and after](figures/before-and-after.png)

Genes on the diagonal did not change. The red ones are known to answer to interferon. `ISG15` and `IFI6` rise in monocytes and T cells alike. `CXCL10` and `CCL8` rise far more in monocytes.

The table `b_cells.csv` lists the genes that change most clearly in B cells. On the map, the three kinds of gene look like this:

![Three genes, untreated and treated](figures/maps.png)

- `CD3D` marks T cells, whatever the treatment.
- `GNLY` marks NK cells and some T cells, whatever the treatment.
- `IFI6` is switched on by interferon in every type.

Violins show the same by type:

![Three genes by type](figures/violins.png)

`CXCL10` answers strongly in monocytes, dendritic cells and B cells, and barely in most T cells.

## Common mistakes

- **Testing genes on integrated values.** Integration is for groups and maps. Compare genes with the measured, normalized values.
- **Always integrating.** Look at the map without it first. If the samples already mix, leave it out.
- **Trusting it blindly.** If a type exists in one sample only, integration may push it into another type. Check with known markers.
- **Reading these p-values as proof about people.** They count cells. The lesson before shows how to test donors.

## Exercises

1. Without integration, in how many of the 26 groups do at least nine of ten cells come from one condition?
2. Which gene leads the list of markers of CD16 monocytes that hold in both conditions?
3. How many genes have an adjusted p-value below 0.05 between treated and untreated NK cells, tested by cells?
