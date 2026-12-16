# Knowledge graphs

Proteins work by touching each other, and a graph is the way to ask about that: who touches whom, how far apart two of them are, and what one of them holds together. In ten steps you build the network around p53, the protein that is changed in about half of all cancers, and then take p53 away.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Read which proteins touch each other

Each line of the file has two proteins and a score.

{python} `to_dicts` gives a list with one dict for each row.

{r} `bl$read_tsv` gives a data frame.

{javascript} A table has `columns` and `rows`, and each row is an array.

## Step 2: Make a graph of the surest ones

With a score of at least 0.95, 22 interactions are left. Adding one also adds its two proteins, so the graph needs nothing else, and all 19 proteins are still in it.

{python} A graph is a plain dict. `bl.add_edge` leaves it as it is and gives a new one, so keep what it gives.

{r} A graph is a plain list. `bl$add_edge` leaves it as it is and gives a new one, so keep what it gives.

{javascript} A graph is a plain object. `bl.addEdge` leaves it as it is and gives a new one, which `reduce` hands to the next row.

{dotnet} A graph is a `JsonObject`. `bl.AddEdge` leaves it as it is and gives a new one, so keep what it gives.

{go} `build` and `show` are in the setup. `AddEdge` leaves a graph as it is and gives a new one, so keep what it gives.

{dart} A graph is a plain map. `bl.addEdge` leaves it as it is and gives a new one, which `fold` hands to the next row.

{c} `build`, `show` and `print_size` are in the setup. `add_edge` gives a new graph, so free the old one.

## Step 3: See what p53 touches

The gene of p53 is called `TP53`. BAX is not among the four, although p53 is known to switch it on: the graph holds what the file says and nothing more.

## Step 4: Find the best connected

BRCA1, not p53, has the most partners here. How well connected a protein looks depends on which ones you ask about, and this set has many that repair DNA.

## Step 5: Find a way through the network

The shortest way from RB1, which holds back the copying of DNA, to BAX, which starts the death of a cell. It goes through p53.

## Step 6: Find the parts it is made of

Inside a part, every protein can be reached from every other. There are three. The first cuts up a dying cell, and the last one starts the copying of DNA.

## Step 7: Look again with the less sure ones

With all 29, the part that cuts up the cell joins the large one, so a limit you choose can change the answer. CDKN1A is still not connected to p53, though it is one of the best known things p53 controls. p53 switches on its *gene*, and that is not two proteins touching.

## Step 8: Take p53 away

The large part falls into three, and each has its own work: BRCA1 and its neighbours repair DNA, BAX and BCL2 decide whether the cell dies, and E2F1, MDM2 and RB1 control its growth. This is why losing p53 does so much harm.

## Step 9: Look at one part by itself

Four proteins can have at most six interactions, and these four have all six. They work as one group to repair DNA that is broken right through.

## Step 10: Ask who controls whom

Here the edges have a direction, and the script names them itself. p53 switches on CDKN1A, which stops CDK2, and so on down to CCNE1, which starts the copying of DNA. There is no way back: a signal goes along the arrows only.

{go} Where there is no way, `ShortestPath` gives `nil`.

{c} Where there is no way, `shortest_path` gives `null`.

## Want to know more?

- Next: more [tutorials](https://www.biolang.dev/docs/tutorials/index.html), written in BioLang.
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
