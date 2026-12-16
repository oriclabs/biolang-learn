# RNA-seq

Many asthma inhalers contain a steroid. Which genes does it switch on or off in the muscle of the airways? [Himes and colleagues (2014)](https://doi.org/10.1371/journal.pone.0099625) grew muscle cells from four people, treated half of each with the steroid dexamethasone, and counted the RNA of every gene. In nine steps you go from their counts to a list of genes.

## Data

The program reads [airway_counts.tsv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/airway_counts.tsv), the real counts of the study (2.3 MB), and [airway_samples.tsv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/airway_samples.tsv), which says what each sample is. Save them in a folder `data`, beside the program. Files of your own work too, if their names in step 1 are changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the counts and the samples

The first table has a row for each gene and a column for each sample. Each number is how many pieces of RNA came from that gene. The second table has a row for each sample: whose cells they are, and whether they were treated (trt) or not (untrt).

{python} `col()` gives a column as an ordinary list.

{r} R can read the files itself. A data frame goes to any BioLang function as it is.

{javascript} A table over 1 MB stays in BioLang's memory. You use it like any other, with `col()` and `nrow()`.

{c} `call`, `part`, `column` and `item` are in the setup. Every result is JSON text.

## Step 2: Leave out genes with hardly any reads

Most of the 63,677 genes are silent in these cells. They can tell you nothing, and each one tested makes the correction in step 6 harder. Keep those with at least 10 reads in at least four samples, as there are four samples of each kind.

## Step 3: How deeply was each sample sequenced?

One sample has twice as many reads as another, because more of it went through the machine. A size factor says how much deeper a sample is than the typical one. It is the middle value over all genes, so a few very busy genes cannot pull it along as they would pull a total.

{dotnet} `Numbers`, in the setup, makes an ordinary array of a column.

{go} The first value of each row is the name of the gene, so the counts start at 1.

## Step 4: Make the samples comparable

Divide each count by the size of its sample and write it as counts per million. Then take the logarithm to base 2: a difference of 1 now means twice as much, and −1 half as much. The 1 that is added keeps a count of zero from going wrong.

{python} `table()` makes a table from a dictionary of lists.

{r} `Map` goes through the columns and the size factors together.

{javascript} `table()` makes a table from an object of arrays.

{dotnet} `Wire.Columns` makes a table from names and lists.

{dart} Dart has only the natural logarithm, so divide by `ln2`.

{c} `log_list`, in the setup, goes through a column and writes the new one. `bind_cols` adds it to the table.

## Step 5: Describe the experiment

People differ. Each person gave one treated and one untreated sample, so compare within the person. `~ cell + dex` says just that: allow for whose cells they are, then ask about the steroid. The untreated samples are the reference, so a positive answer means more RNA with the steroid.

## Step 6: Test every gene

Fit the same small model to each gene. With only eight samples, the spread of a single gene is a poor guess, so the test borrows from the spread of all the others. This is the method of limma. With 16,139 tests, hundreds would look interesting by chance, so use the adjusted p-value.

{go} The test gives a map, and `results` is its table.

{dart} The test gives a map, and `results` is its table.

{c} The test gives a record, and `part` takes the table out of it.

## Step 7: Up or down, and by how much?

A change can be certain and still be tiny. Look at the size as well: 1 or more is at least twice as much RNA, and −1 or less is at most half.

## Step 8: Look at genes named in the paper

Always check a result against something already known. The paper calls the first three genes well known for answering to steroids. The fourth, CRISPLD2, had been studied less, and the authors measured it again in two other ways and found more of it. Here all four go up, six to nine times.

## Step 9: Save the genes that changed

Write them to a CSV file, which a spreadsheet can open, and read it back to check.

{c} Every value from `call` and `part` is yours to free.

## Want to know more?

- [More than 30 samples](https://github.com/oriclabs/biolang-samples#samples): file formats, statistics, differential expression and more.
- [More tutorials](https://www.biolang.dev/docs/tutorials/index.html), written in BioLang.

{python} [The Python guide](https://www.biolang.dev/docs/tools/python.html): values, errors and a small analysis.

{python} [Every function you can call from Python](https://www.biolang.dev/docs/tools/python-builtins.html)

{r} [The R guide](https://www.biolang.dev/docs/tools/r.html): values, errors and a small analysis.

{r} [Every function you can call from R](https://www.biolang.dev/docs/tools/r-builtins.html)

{javascript} [The JavaScript guide](https://www.biolang.dev/docs/tools/javascript.html): values, errors and a small analysis.

{javascript} [Every function you can call from JavaScript](https://www.biolang.dev/docs/tools/javascript-builtins.html)

{dotnet} [The .NET guide](https://www.biolang.dev/docs/tools/dotnet.html): values, errors and a small analysis.

{dotnet} [Every function you can call from C#](https://www.biolang.dev/docs/tools/dotnet-builtins.html)

{go} [The Go guide](https://www.biolang.dev/docs/tools/go.html): values, errors and a small analysis.

{go} [Every function you can call from Go](https://www.biolang.dev/docs/tools/go-builtins.html)

{dart} [The Dart guide](https://www.biolang.dev/docs/tools/dart.html): values, errors and a small analysis.

{dart} [Every function you can call from Dart](https://www.biolang.dev/docs/tools/dart-builtins.html)

{c} [The C guide](https://www.biolang.dev/docs/tools/c.html): values, errors and a small analysis.

{c} [Every function you can call from C](https://www.biolang.dev/docs/tools/c-builtins.html)
