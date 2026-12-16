# FASTQ quality control

A sequencing machine reads millions of short pieces of DNA, and some of them come out badly. Before you use them, you check how good they are, cut off the bad ends and leave out the worst. In nine steps you do that for 200 reads and save the good ones to a new file.

## Data

The program reads [reads.fastq](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/reads.fastq), a small file made for learning. Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the file

A FASTQ file holds reads. Each one has a name, its bases, and a quality letter for every base. Load them, count them, and look at the first.

{python} `read_fastq()` gives a table, and `to_dicts()` turns it into a list with one dictionary per read.

{r} `read_fastq()` gives an ordinary data frame, one row per read.

{javascript} `toRows()` gives one object per read.

{dotnet} `ReadFastq` gives a table. Its columns hold JSON values, and a DNA sequence is `{"$dna": "ATG"}`.

{go} `Records()` gives one map per read. The program keeps them in a `read` struct, which the setup defines.

{dart} `toRecords()` gives one map per read.

{c} C reads the file itself, four lines for each read: its name, its bases, a `+`, and its quality.

## Step 2: Quality letters are scores

Each quality letter stands for a number: its character code less 33. That number is called a Phred score, and a higher one is better.

{javascript} JavaScript can do this one by itself.

## Step 3: What a score means

The score says how likely it is that the base is wrong. With Q10 it is 1 in 10, with Q20 it is 1 in 100, and with Q30 it is 1 in 1,000.

## Step 4: The mean quality of each read

One number for a whole read makes reads easy to compare. The fifth one is clearly worse than the others.

{r} `bl$mean_phred` is an R function, so `vapply()` can call it on every read; `numeric(1)` says that each answer is one number.

{c} `mean_quality`, in the setup, calls BioLang's `mean_phred`.

## Step 5: How many reads are good?

Sort the reads into three groups. A mean of 30 or more is good; below 20 is poor.

## Step 6: Trim the bad end

Quality usually falls towards the end of a read, so cut that end off. `trim_quality` looks at 5 bases at a time and keeps the read up to the last place where their mean is at least 20. Almost nothing is left of the fifth read.

{go} `TrimQuality` can return more than one type, so `.(string)` says which one this is.

{c} `trimmed_length`, in the setup, calls `trim_quality` and counts the bases that are left.

## Step 7: Keep the good reads

After trimming, keep a read if it still has at least 50 bases and a mean quality of at least 25. Very short reads are hard to place on a genome.

## Step 8: Before and after

Compare the reads you started with and those you kept. The mean is over all the bases, so a longer read counts for more. The GC content is the mean of the kept reads.

## Step 9: Save the clean reads

Write the reads you kept to a new FASTQ file, and read it back to check. This is the file you would use from here on.

{javascript} A FASTQ file has four lines for each read: its name, its bases, a `+`, and its quality.

{dotnet} `Wire.Columns` makes a table from arrays.

{dart} A `BlTable` is made from column names and rows.

{c} `fastq_stats` takes the name of a file, and counts its reads among other things.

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
