# Proteins

Haemoglobin carries oxygen in your blood. It is built from two alpha and two beta chains. In sickle cell disease a single amino acid of the beta chain is different. In nine steps you read the chains, measure them, make that change yourself, and compare them with each other and with a mouse's.

## Data

The program reads [haemoglobin.fasta](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/haemoglobin.fasta), three proteins from [UniProt](https://www.uniprot.org/). Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read the proteins

A FASTA file has a name and a sequence for each protein, with one letter for each amino acid. UniProt puts three things in the name, with bars between them; the last is the one to read. The file holds the human alpha and beta chains and the beta chain of a mouse.

{c} `call`, `item`, `field` and `text_of` are in the setup. Every result is JSON text.

## Step 2: What is it made of?

Count the letters of the human beta chain. L is leucine, the most common here together with valine. H is histidine: one of them holds the iron that binds oxygen. C is cysteine.

## Step 3: Weight and charge

The weight is in kilodaltons; one dalton is about the weight of a hydrogen atom. The isoelectric point is the pH at which the protein has no net charge. Laboratories use both to separate proteins.

## Step 4: Find a letter

Where are the two cysteines? BioLang counts from 0, so add 1 to count as biologists do. Older papers leave out the first amino acid, M, which the cell cuts off: what they call cysteine 93 is number 94 here.

## Step 5: Make the sickle cell change

The seventh letter, E, becomes V. That is all. Older papers call it number 6, again without the M.

{python} `str()` gives the letters as text, and `bl.Protein` makes a protein of text.

{r} `bl_protein()` makes a protein of text.

{javascript} `String()` gives the letters as text, and `bl.protein()` makes a protein of text.

{dotnet} A protein is JSON with its letters under `$protein`. `Wire.Protein` makes one of text.

{go} `biolang.Protein` is a kind of string, so it can be cut and joined like one.

{dart} `toString()` gives the letters as text, and `Protein()` makes a protein of text.

## Step 6: What does the change do?

BLOSUM62 is a table of how often one amino acid takes the place of another in related proteins. A swap seen more often than chance scores above zero, as E to D does. E to V is below zero. E has a negative charge and V has none, so the charge at pH 7 goes up by one. The hydropathy goes up too: the protein avoids water a little more. Once the blood has given up its oxygen, that V fits into a pocket of the next molecule, and the molecules join into long fibres.

## Step 7: Align the two chains

Alpha and beta differ in length, so gaps are needed to line them up. An alignment adds the BLOSUM62 scores and subtracts for gaps: 10 for each gap and 1 for each letter in it. Unrelated chains of this length would score far lower: these two come from the same ancestral gene.

{r} The numbers are written with an L, which makes them whole numbers in R.

## Step 8: Compare with the mouse

The two beta chains have the same length and need no gaps. Four in five letters are the same, although the last shared ancestor of people and mice lived more than 60 million years ago. The differences are written as biologists write them: P6D has P in the human at place 6, and D in the mouse.

## Step 9: Save a table

Put the names and weights in a table, write it to a CSV file, and read it back to check.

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
