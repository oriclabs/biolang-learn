# Which cells are these?

**The question.** You have 1,000 cells of a mouse embryo and what each gene did in them. Which are heart, blood or brain?

**Why it matters.** Later steps compare cell types with each other. If the names are wrong, so is every result after them.

**The goal.** Put like cells into groups, find the genes that mark a group, and give every cell a name in two ways: from the
most alike cells of a labelled atlas, and from sets of marker genes.

## What you will learn

- How cells are grouped by the neighbours they share, and what sets the number of groups.
- What the AUC of a marker gene says.
- How a cell takes its name from an atlas, and when to doubt it.
- Why marker sets alone often give a poorer answer.

## Data

| File | What it holds |
|---|---|
| `counts-5.rds`, `cells-5.rds` | sample 5 of the lessons before: 2,411 cells and what the authors know of them |
| `genes.rds` | the identifier and the symbol of each gene |
| `atlas-counts.rds`, `atlas-cells.rds`, `atlas-maps.rds` | sample 29 of an atlas of normal mouse embryos: 7,569 cells with their types and maps |

## Step: Load the cells.

The course takes 1,000 of the cells at random to save time. Random draws differ between programs, so BioLang and Python draw here as
R does with `set.seed(123)`: all three work on the same 1,000 cells. Then come the steps of the last lesson: normalise,
choose genes, and reduce them to 25 dimensions.

## Step: Group the cells.

Each cell is joined to those with which it shares near neighbours; the more it shares, the stronger the tie. The **Louvain**
method then looks for groups with many ties inside and few to the outside.

| Setting | Groups |
|---|---|
| Louvain, 10 neighbours | 14 |
| Louvain, 30 neighbours | 7 |
| Leiden, 10 neighbours, resolution 0.5 | 7 |

None of them is "the right one". More neighbours or a lower resolution give fewer and larger groups. Take the setting that fits your question:
seven groups to see the main tissues, fourteen to tell parts of the brain apart. The number of a group means nothing.

## Step: Find the genes that mark a cluster.

For each gene, cluster 1 is compared with every other cluster by the **AUC**: take one cell of each at random; how often
is the gene higher in the cell of cluster 1? 0.5 is a coin toss, 1 is always. The mean over the other clusters puts Ptn and Sox2
on top, with 0.92. Both are genes of the growing nervous system.

Look at the figure too. Sox2 is also on in clusters 5, 6 and 9: they are nervous tissue as well, or near to it. One gene seldom
marks a cluster; a few together do.

Do not read p-values from such a test. The same genes made the clusters, so of course they differ between them.

## Step: Load a labelled atlas.

The atlas was labelled by the people who made it. 2,000 of its cells are drawn, those without a type are left out, and so are types with fewer
than ten cells: a type known from three cells is not known. 1,679 cells of 19 types remain.

A name can only come from this list. A cell of a type that the atlas lacks still gets a name, a wrong one.

## Step: Name each cell after the most alike cells.

This is the method of **SingleR**. For each pair of types it takes the genes that tell them apart, then compares the *order* of
these genes in your cell with that in the atlas cells (Spearman's correlation). The type with the highest score wins, and
close rivals are compared again on their own genes. Orders are used because they do not depend on how deep a cell was sequenced.

775 of the 1,000 cells get the name that the authors gave them. Most others are near misses:

- Erythroid1 became Erythroid2 (22 cells): steps of one path, in which red blood cells ripen.
- Mesenchyme became extra-embryonic mesoderm (17 cells): close tissues.
- 55 cells are doublets or stripped nuclei for the authors. The atlas has no such types, so they cannot match.

21 names are doubtful, because the winner hardly stands out from the rest. They are left empty in `sure`. In the
heatmap of scores a good name is one bright band. The two erythroid types are bright together: the cells are blood for sure, but which of the two is less sure.

## Step: Name each cell by sets of genes.

Without an atlas, you can use lists of genes for each type. Here they are the 100 best markers of each type of the atlas; often they come
from the literature. **AUCell** ranks the genes of a cell and looks how early those of a set come. It takes no other cell into account.

Only about 505 of the 1,000 cells get the authors' name this way. The sets explain it: Erythroid2 and Erythroid3 share 74 of their 100 genes, so
about 100 cells of Erythroid3 are named Erythroid2. Sets work for types that lie far apart, not for neighbours.

The last figures show the scores of each set. For Erythroid3 there are two humps, cells which are blood and cells which are not, and a
limit between them is easy to see. For Neural crest there is one hump: this set does not tell the cells apart.

## Common mistakes

- **Taking the clusters for cell types.** They are groups of like cells, and their number is your choice.
- **Trusting a name because a program gave it.** Look at the score and at the marker genes.
- **Using an atlas of another tissue or age.**
- **Taking the highest of many weak scores.** Allow for "I do not know".

## Your own data

1. Cluster with two or three settings and see which groups stay together.
2. Find an atlas of the same tissue, species and age. The names are only as good as the atlas.
3. Match genes by the same kind of name in both, symbols or identifiers.
4. Compare names and clusters in a table, as here. A cluster with many names needs a closer look.

## Exercises

1. Take only 5 neighbours for the graph. How many clusters do you get from the 1,000 cells?
2. Which gene marks Cardiomyocytes best among the cells with the authors' own labels, by the mean AUC?
