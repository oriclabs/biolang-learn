# Enrichment

The RNA-seq tutorial ended with a list of genes that a steroid changes in the muscle of the airways. A list of genes is hard to read. Enrichment asks which pathways it touches more often than chance would. In nine steps you test it against the pathways of [Reactome](https://reactome.org/).

## Data

The program reads [steroid_results.csv](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/steroid_results.csv), the results of the RNA-seq tutorial for every gene, and [reactome.gmt](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/reactome.gmt), the pathways of Reactome, version 98 (1 MB). Save them in a folder `data`, beside the program. Files of your own work too, if their names in step 1 are changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the results for every gene

Each row is a gene: its name, its change as a logarithm to base 2, and its adjusted p-value. You need every gene that was measured, not only those that changed, as step 4 shows.

{c} `call`, `number` and `column` are in the setup. Every result is JSON text.

## Step 2: Take the genes that were turned down

Keep those with an adjusted p-value below 0.05 and at most half as much RNA. Genes that went up and genes that went down usually tell different stories, so test them apart.

## Step 3: Read the pathways

A GMT file has a pathway on each line: its name, an identifier, and its genes, with tabs between them. Most collections of gene sets come in this format, so you can use another one in the same way.

{dotnet} A map is JSON with its values under `$map`.

## Step 4: Keep only what could have been found

This is the step people most often get wrong. A gene that is silent in these cells could never be on your list, so it must not count. The background is the genes that were measured and are in at least one pathway. Then leave out very small pathways, which say little, and very large ones, which are too general.

{python} A set makes looking up a gene fast.

{go} `among` and `setOf` are in the setup.

{c} `read_list` takes the texts out of JSON. `among` looks genes up in a sorted list, which is fast. `sets` is the JSON text that step 7 sends.

## Step 5: Look at one pathway

Interleukins 4 and 13 are signals of the immune system that take part in asthma. Of the 74 genes of their pathway, 10 are on your list. If the list had been drawn by chance, you would expect one or two.

## Step 6: Could that be luck?

Think of a bag with 7,985 balls, 74 of them red. Draw 144. How likely are 10 red ones or more? That is the hypergeometric test. `phyper` gives the chance of at most so many, so ask for 9 and take the answer from 1.

{r} The L in `1L` makes a whole number in R.

## Step 7: Test every pathway

With 1,567 tests, about 80 would have a p-value below 0.05 by chance alone. The adjusted p-value, called `fdr` here, allows for that.

{python} `enrich()` takes the genes, the pathways and the size of the background, and gives a table with the best first.

{r} `enrich()` takes the genes, the pathways and the size of the background, and gives a data frame with the best first.

{javascript} `pAdjust()` with `"bh"` is the Benjamini-Hochberg correction.

{dotnet} `Enrich` takes the genes, the pathways and the size of the background, and gives a table with the best first.

{go} `Enrich` takes the genes, the pathways and the size of the background, and gives a table with the best first.

{dart} `enrich()` takes the genes, the pathways and the size of the background, and gives a table with the best first.

{c} `enrich` takes the genes, the pathways and the size of the background, and gives a table with the best first.

## Step 8: Read the top of the list

The first three overlap: each lies inside the one before, so they are one finding and not three. The fourth is the pathway of step 5. A newer asthma medicine, [dupilumab](https://doi.org/10.1056/NEJMoa1804092), blocks it on purpose. Enrichment tells you where to look. It does not prove that a pathway is switched off.

## Step 9: Save the pathways

Write them to a CSV file, which a spreadsheet can open, and read it back to check.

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
