# Too large for memory?

**The question.** A study of a mouse brain has 1.3 million cells. As a plain table its counts need more than 100 GB of memory.
How do you work with such data on a normal computer?

**Why it matters.** Studies grow faster than computers. Most steps never need all cells at once, if you know how to ask for them.

**The goal.** Measure 20,000 cells of that study piece by piece, use fast approximations and check what they cost, and pass data on to other programs.

## What you will learn

- Read a part of a file and leave the rest on disk.
- Use several processors at once, and when that does not help.
- What an approximate search for neighbours gets wrong.
- Exchange data between BioLang, Python and R.

## Data

| File | What it holds |
|---|---|
| `brain-counts.h5` | the counts of 20,000 cells of a mouse brain, for 27,998 genes |
| `brain-genes.rds` | the identifier and the symbol of each of these genes |
| `counts-5.rds`, `cells-5.rds`, `genes.rds` | sample 5 of the lessons before |
| `krumsiek11.h5ad` | 640 simulated blood cells, as an example of the format of Python's scanpy |

## Step: Look into the file.

`brain-counts.h5` is an **HDF5** file. It can hold many tables, each cut into blocks that are compressed one by one. A program can read
the blocks it needs and skip the others.

`h5_contents` shows what is inside without reading it: one table of 20,000 × 27,998 numbers. It takes 76 MB on disk. In
memory, as a full table of 8 bytes a number, it would take 4.5 GB, because 9 of 10 numbers are 0 and cost as much as the others.

## Step: Read it piece by piece.

2,000 cells are read at a time, and only the numbers other than 0 are kept. From each piece come three values for every cell: its counts,
its genes, and its share of counts from mitochondria. Then the piece is thrown away. So the memory needed depends on the size of a piece,
not on the size of the file.

Many steps can be done like this: sums, means, filters, normalising. Others need all cells at once, such as finding the nearest neighbours. For them,
first make the data smaller, for example with 25 components in place of 27,998 genes.

R does the same behind the scenes. Its `HDF5Array` looks like a matrix, but is only a pointer to the file, 2.5 kB in size.

## Step: Use every processor.

`par_map` does the same work on several items at once. The result is the same as one after the other, and must be.

It pays for long and separate tasks. It does not pay when each task is tiny, when all of them wait for the same disk, or when each needs
much memory: four pieces at once need four times the memory.

## Step: Find near neighbours fast.

To find the nearest neighbours for certain, each cell must be compared with every other. For 1.3 million cells that is more than 800 billion
comparisons. A fast search sorts the cells into trees first and looks only in the right branches. It may miss a neighbour.

Here both ways can be compared. The fast search finds 99.2% of the neighbours, and most cells stay in the
same cluster. In R, one of the 17 clusters splits in two. Another number of neighbours changes more than that.

## Step: Find components fast.

The same question for principal components. The exact method finds all of them, the fast one only the few you ask for.
The two agree to eight digits or more, so the difference has no meaning for biology.

One detail: the sign of a component is arbitrary. Two programs may give the same component with all signs turned. Turn them the
same way before you compare.

This is the way to trust an approximation: try it once on a small set where the exact answer can be had.

## Step: Exchange the data with other programs.

Python's scanpy keeps single-cell data in `.h5ad` files, R's Seurat and Bioconductor in objects of their own. An `.h5ad` file can be read by all of
them, so it is the best format to pass on. The example file is read, then sample 5 is written with its counts, its normalised values
and its cell types, and read again to check that nothing was lost.

## Common mistakes

- **Reading everything to look at a corner.** Ask for rows and columns.
- **Making a sparse table full.** One careless step fills the memory.
- **Buying speed that nobody needs.** Below some 10,000 cells, exact methods take seconds.
- **Not checking a converted file.** Compare sizes, names and totals after each conversion.

## Your own data

1. Look at the contents of the file and work out the size of the full table: cells × genes × 8 bytes.
2. Choose a piece that fits into a tenth of your memory.
3. Test the program on two pieces before you run all.
4. Keep the counts in the file. Save results in small tables beside it.

## Exercises

1. Write the counts of sample 5 into an HDF5 file as a sparse table and read them back. How many numbers are not 0?
2. How many of the 20,000 brain cells have fewer than 1,000 genes?
