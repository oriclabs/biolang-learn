# Variants

A variant is a place where someone's DNA differs from the reference genome. A variant caller writes them to a VCF file, good and doubtful ones together. In nine steps you read such a file, keep the variants you can trust, and find the genes they are in.

## Data

The program reads [patient.vcf](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/patient.vcf), a small file with 16 variants of one person, made for learning. Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the file

Each variant has a chromosome, a position, the base in the reference and the base found instead. The quality says how sure the caller is. The genotype covers both copies of the chromosome: 0 is the reference and 1 is the new base, so 0/1 means that one copy has changed. Turn the variants into a table, and everything you know about tables works here too.

{python} `to_dicts()` gives the rows as ordinary dictionaries.

{r} `to_table()` gives an ordinary data frame.

{javascript} `toRows()` gives one object per row.

{go} `rows`, from the setup, gives one map per row.

{dart} `toRecords()` gives one map per row.

{c} `call`, `column`, `item` and `field` are in the setup. Every result is JSON text.

## Step 2: What kinds are there?

A SNP is one base changed into another. An indel adds or removes bases. This counts every new allele, so a place where both copies changed in different ways counts twice: 16 places give 17.

{javascript} `alleles`, in the setup, makes a variant for each new allele, and `isSnp()` and `isIndel()` say what it is.

## Step 3: Keep the calls you can trust

The caller marks its own doubts: keep the variants it passed. Then ask for a quality of at least 30, which is one chance in 1,000 of being wrong.

## Step 4: How many reads are behind each one?

DP, the depth, is how many reads cover the place. With only a few reads, chance can look like a variant, so leave out those with fewer than 10. `allele_freq` takes the number out of the INFO column; without the `DP` it gives AF, the share of the reads with the new base.

## Step 5: Transitions and transversions

Changes between A and G, or between C and T, are transitions; all others are transversions. Transitions are more common in nature. Over a whole human genome the ratio is about 2, and a much lower one is a sign of false calls. With 12 variants it does not mean much yet.

## Step 6: One copy or both?

A variant is homozygous when both copies of the chromosome have the same new base, 1/1, and heterozygous when the two copies differ, 0/1. The genotype 1/2 is the place with two new alleles. Its copies differ, so it counts as heterozygous. One person usually has more heterozygous variants than homozygous ones.

{python} `count_by()` gives a list of dictionaries with a `key` and a `count`, most frequent first.

{r} `count_by()` gives a list with a `key` and a `count` in each item, most frequent first. `counts`, in the setup, makes one line of it.

{javascript} `countBy()` gives an array of objects with a `key` and a `count`, most frequent first.

{dotnet} `CountBy` gives records with a `key` and a `count`, most frequent first. `Counts`, in the setup, makes one line of them.

{go} `CountBy` gives maps with a `key` and a `count`, most frequent first. `counts`, in the setup, makes one line of them.

{dart} `countBy()` gives maps with a `key` and a `count`, most frequent first. `counts`, in the setup, makes one line of them.

{c} `print_counts`, in the setup, counts the rows for each value you name.

## Step 7: Count for each chromosome

Count the rows for each value of a column.

## Step 8: Which genes are they in?

Put the variants beside a list of genes and keep the overlaps. Take care with the positions: VCF counts from 1, while gene files in BED format count from 0 and leave the end out. So a variant at 100 goes from 99 to 100. The genes here are made up.

{r} The `L` makes a whole number, which is what positions are.

{go} Whole numbers in a table come back as `int64`.

{c} The positions are written as a table of their own, and `bind_cols` puts the two side by side.

## Step 9: Save the good ones

Write the variants you kept to a new VCF file, and read it back to check.

{javascript} A VCF file is lines of text with tabs between the values.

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
