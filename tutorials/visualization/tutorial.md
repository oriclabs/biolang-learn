# Plots

A table of 14,981 genes is too much to read, but a picture of it is not. In five steps you draw the results of the RNA-seq tutorial four ways: a histogram, a volcano plot, a heatmap and a box plot. Each picture is an SVG file, which a browser opens and which stays sharp at any size.

## Data

The program reads [steroid_results.csv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/steroid_results.csv), the results of the RNA-seq tutorial for every gene, and [steroid_levels.csv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/steroid_levels.csv), how active the 20 genes at its top are in each sample. Save them in a folder `data`, beside the program. Files of your own work too, if their names in step 1 are changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the results for every gene

Each row is a gene: its name, its change as a logarithm to base 2, and its adjusted p-value. A change of 1 means twice as much RNA with the steroid, and -1 half as much.

{c} `call`, `number`, `column` and `save` are in the setup. Every result is JSON text.

## Step 2: Draw a histogram of the changes

Look at this first. A histogram counts how many genes lie in each range of change. A drug should leave most genes alone, so expect one tall peak at 0. A peak anywhere else often means that the samples were not made comparable.

{r} `invisible()` keeps R from printing the name of the file.

{go} `options` and `must` are in the setup.

{c} A picture is a JSON text too, so it goes to `save_svg` as it is.

## Step 3: Draw a volcano plot

Each point is a gene. Right of the middle it went up, left of it down, and the higher it is, the harder it is to explain by chance. The colours mark the genes that at least doubled or halved with an adjusted p-value below 0.05. Those are the genes that the program counts.

## Step 4: Draw a heatmap of the top genes

Each row is a gene and each column a sample. Some genes are always far more active than others and would hide the rest, so turn each row into z-scores: how many standard deviations a sample is from the mean of its gene. Every row then uses the same colours. The two halves look very different, but these 20 genes were picked for that, so the heatmap is no proof by itself.

{python} `to_dicts()` gives each row as a dict.

## Step 5: Look at one gene

PER1 is part of the body clock, and steroids are known to switch it on. Here the levels are logarithms to base 2, so a rise of 3 is eight times as much RNA. A box shows the median and the middle half of the values. With four samples in each group, draw the points as well, so that readers can see how few there are.

{python} `layered_plot()` draws one layer on top of another, here points on boxes.

{r} `layered_plot()` draws one layer on top of another, here points on boxes.

{javascript} `layeredPlot()` draws one layer on top of another, here points on boxes.

{dotnet} `LayeredPlot` draws one layer on top of another, here points on boxes.

{go} `LayeredPlot` draws one layer on top of another, here points on boxes.

{dart} `layeredPlot()` draws one layer on top of another, here points on boxes.

{c} `layered_plot` draws one layer on top of another, here points on boxes.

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
