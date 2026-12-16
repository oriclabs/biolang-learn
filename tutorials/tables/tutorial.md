# Working with tables

Much of bioinformatics is tables: genes in the rows, samples in the columns. In nine steps you take a small table of ten genes and choose, filter, sort, group, join and reshape it, then save the genes you want to a new file.

## Data

The program reads [expression.csv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/expression.csv), a small table made for learning. Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the file

Each row is a gene. It has the gene's level in three samples, whether the gene belongs to the treatment or the control group, and two results of a test. Load the table and look at its size, its columns and its first row.

{python} `to_dicts()` gives the rows as ordinary dictionaries. If you use pandas, `to_pandas()` gives a DataFrame, and every function here takes one too.

{r} `read_csv()` gives an ordinary data frame, so everything you know about those still works.

{javascript} `toRows()` gives one object per row.

{dotnet} `Print`, from the setup, writes a line for each row.

{go} `rows`, from the setup, gives one map per row. `ReadCsv` can return more than one type, so `.(biolang.Table)` says which one this is.

{dart} `toRecords()` gives one map per row. `readCsv()` can return more than one type, so `as BlTable` says which one this is.

{c} `call`, `column`, `item` and the functions that print are in the setup. Every result is JSON text.

## Step 2: Choose columns

Keep only the columns you need, and give one a clearer name. You get a new table each time; the one you started with stays as it was.

## Step 3: Filter rows

Keep the rows that match a rule: first the genes in the control group, then those above 10 in the first sample.

{javascript} The rule is a function of your own. It gets one row at a time.

## Step 4: Sort

Put the highest genes in the first sample at the top, and keep three.

{r} The `L` in `3L` makes it a whole number.

## Step 5: Add a column

Work out each gene's mean over its three samples, and add it to the table as a new column.

{python} `bind_cols()` puts two tables side by side.

{r} `row_means()` takes a matrix of numbers. `$` adds a column to a data frame, as always in R.

{javascript} `mutate()` adds a column with what your function gives for each row.

{dotnet} `Wire.Columns` makes a table from arrays, and `BindCols` puts two tables side by side.

{go} `BindCols` puts two tables side by side.

{dart} `bindCols()` puts two tables side by side.

{c} The new column is written as a table of its own, and `bind_cols` puts the two side by side.

## Step 6: Group and summarize

Split the table by the `condition` column, then describe each group: how many genes it has, their mean and the highest one.

## Step 7: Join two tables

A second table says which chromosome three of the genes are on. An inner join puts the two together and keeps the genes that are in both. An anti join does the opposite: it keeps the genes the second table does not have.

## Step 8: One row for each measurement, and back

Many plots and tests want one measurement in each row, not one sample in each column. Ten genes in three samples become 30 rows. Then turn it back into 10.

## Step 9: Put it together and save

Take the treated genes, highest mean first, keep three columns and save them as a CSV file. Read it back to check.

{javascript} A CSV file is lines of text with commas between the values.

{c} Every value from `call` is yours to free.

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
