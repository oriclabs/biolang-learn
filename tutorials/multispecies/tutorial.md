# Comparing species

Species that split recently have had less time to become different. So the same gene, read in several species, tells you how they are related. In seven steps you compare one gene of a human, four apes and a macaque, and build the tree.

## Data

The program reads [primate_cytb.fa](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/primate_cytb.fa), the cytochrome b gene of six primates, from the RefSeq database. Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the same gene of six species

Cytochrome b helps cells to make energy from food. Its gene is in the mitochondria, which have DNA of their own. That DNA changes faster than the rest, so even close relatives differ. In all six species the gene has the same length, and its letters line up without gaps.

{dotnet} A gene is JSON with its letters under `$dna`. You can pass it on as it is.

{go} `must` is in the setup.

{c} `call`, `number`, `item`, `text_of` and `differ` are in the setup. Every result is JSON text.

## Step 2: Compare each gene with the human one

Count the places where the letters differ. The chimpanzee is closest, with the gorilla not far behind. The macaque is a monkey and not an ape, and it differs the most.

## Step 3: Translate the genes

Mitochondria read the genetic code a little differently: TGA stands for an amino acid, not for a stop. NCBI calls this code table 2. With the standard code the protein ends after 29 letters, which is how you notice the mistake.

## Step 4: Compare the proteins

Here the gibbon looks closer to us than the orangutan, although the DNA says otherwise. A protein is shorter, and many changes in the DNA do not show in it. One list of differences is weak evidence.

## Step 5: Measure every pair

So far you only compared with the human. A distance matrix has the share of differing letters for every pair of species: 15 pairs instead of five.

{python} The rows are numbered from 0, so 1 and 2 are the chimpanzee and the gorilla.

{r} The result is an R matrix, with rows numbered from 1. The chimpanzee and the gorilla are 2 and 3.

{javascript} The rows are numbered from 0, so 1 and 2 are the chimpanzee and the gorilla.

{dotnet} The rows are numbered from 0, so 1 and 2 are the chimpanzee and the gorilla.

{go} The rows are numbered from 0, so 1 and 2 are the chimpanzee and the gorilla.

{dart} The rows are numbered from 0, so 1 and 2 are the chimpanzee and the gorilla.

{c} The rows are numbered from 0, so 1 and 2 are the chimpanzee and the gorilla.

## Step 6: Build the tree

Neighbour joining looks at all the pairs, and joins two branches at a time. It does not say where the tree begins, so put the root on the macaque, which is known to have split off first. Each pair of brackets is a group: human and chimpanzee are together in the innermost one.

## Step 7: Draw the tree

The longer a line from left to right, the more the gene has changed. The short lines in the middle mean that the human, the chimpanzee and the gorilla split within a short time. One gene cannot settle such an order. Whole genomes agree with this tree, but [in about 30% of the genome](https://doi.org/10.1038/nature10842) the gorilla is closer to us or to the chimpanzee than we two are to each other.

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
