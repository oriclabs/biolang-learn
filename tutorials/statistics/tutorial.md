# Statistics

Did the treatment do something, or is it chance? In nine steps you take a small trial of 15 patients on three doses, compare the groups in several ways, fit a line, and correct for testing many genes.

## Data

The program reads [trial.csv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/trial.csv), a small table made for learning. Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the file

Each row is a patient: the group, the dose in mg, the level of one gene before and after treatment, and the level of a second gene, the marker. The dose is 0 for placebo, 10 for low and 20 for high.

{python} `groups` is an ordinary dictionary with a table for each group.

{r} `read_csv()` gives an ordinary data frame, so R's own `split()` works on it.

{javascript} `filter()` takes a function of your own, which gets one row at a time.

{go} `ReadCsv` can return more than one type, so `.(biolang.Table)` says which one this is.

{dart} `readCsv()` can return more than one type, so `as BlTable` says which one this is.

{c} `in_group`, in the setup, gives one column of the patients in a group.

## Step 2: Describe one column

Start with the middle and the spread. The mean and the median are close here, so no single patient pulls the mean away. Half of the patients lie between the two quartiles.

## Step 3: Compare two groups

Is the gene higher on the high dose than on placebo? A t-test compares two means. The p-value says how often a difference this big would turn up by chance if the dose did nothing. The interval says how big the real difference may be, which is often more useful. This is Welch's test, which does not need the two groups to spread equally.

{python} A test gives an ordinary dictionary. Print the whole of it to see what else is there, such as effect sizes.

{r} A test gives an ordinary named list. Print the whole of it to see what else is there, such as effect sizes.

{javascript} A test gives an ordinary object. Print the whole of it to see what else is there, such as effect sizes.

{dotnet} A test gives a `JsonObject`. Print the whole of it to see what else is there, such as effect sizes.

{go} A test gives a map. Print the whole of it to see what else is there, such as effect sizes.

{dart} A test gives an ordinary map. Print the whole of it to see what else is there, such as effect sizes.

{c} A test gives a record as JSON text, and `field`, in the setup, takes one number out of it. Print `t` to see what else is there, such as effect sizes.

## Step 4: The same question, by rank

The Mann-Whitney test, also called Wilcoxon's rank-sum test, looks only at the order of the values, so one extreme patient cannot decide the answer. U is 25 of a possible 25: every patient on the high dose is above every patient on placebo. Choose the test before you see the results, not the one with the better p-value.

## Step 5: Before and after, in the same patients

Each patient was measured twice, so compare every patient with themselves. A paired test does that, and leaves out the differences between patients.

## Step 6: Three groups at once

Analysis of variance, ANOVA, asks if at least one of several groups differs from the others. It does not say which one.

{dotnet} `Anova` takes the groups as one array of arrays.

## Step 7: Do two measurements go together?

A correlation near 1 means that patients high in one gene are high in the other. Pearson's looks for a straight line, Spearman's only at the order. Neither says that one causes the other.

## Step 8: Fit a line

How much does each mg add? The line starts at its value for dose 0 and goes up by the same amount for every mg. R squared is the share of the spread that the line explains. Use the line for doses between those you tested, such as 15 mg, not far beyond them.

## Step 9: Many tests

Test 20 genes that do nothing, and about one will still have a p-value below 0.05. The Benjamini-Hochberg method adjusts the p-values for that. Here are five genes: four are below 0.05 before, and three after.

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
