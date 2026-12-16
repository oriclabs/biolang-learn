# Databases

What is known about a gene is spread over many public databases. In ten steps you follow one mutation through them: the change of a single base that causes sickle cell disease. You start with a gene's name, and end with the structure of the changed protein and the paper of 1956 that found the difference. You need an internet connection.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Find the gene at NCBI

`HBB` is the gene for beta globin, a part of haemoglobin. The search gives numbers, and a second question gives what they stand for. Two genes are found, because `HBB` was once also a name for a keratin gene. So always look at what a search found.

{python} `bl.ncbi_summary` gives a list of dicts, with the fields NCBI sends.

{r} `bl$ncbi_summary` gives a list with one list for each gene.

{javascript} `ask` and `json`, in the setup, fetch an address. The search gives its numbers in `esearchresult.idlist`.

{dotnet} The answers are JSON: `item["name"]` gives a field.

{go} `must` is in the setup. A gene is a `map[string]any`.

{dart} The answers are lists of maps.

{c} The answers are JSON text. `call` and `text_of`, in the setup, ask a question and take one field out.

## Step 2: See where it is in the genome

Ensembl knows the gene's place, and its main transcript: the version of the gene that most work refers to. The gene is on the reverse strand, so its letters are the opposite ones of those in the genome. You need that in step 7.

{javascript} Ensembl adds a version to the name of a transcript, such as `.4`. The other databases don't want it.

## Step 3: Get the bases that code for the protein

A coding sequence starts with `ATG`, ends with a stop codon (here `TAA`), and its length can be divided by three: 444 bases are 148 codons.

## Step 4: Translate them, and compare with UniProt

The 147 amino acids are the same as those of entry P68871 in UniProt, letter for letter. So the two databases mean the same protein, and you can use them together.

{python} `bl.dna` makes a sequence of the letters, and `bl.translate` a protein.

{javascript} `bl.dna` makes a sequence of the letters, and `bl.translate` a protein.

{dotnet} `bl.Dna` makes a sequence of the letters, and `bl.Translate` a protein.

{go} `biolang.DNA` makes a sequence of the letters, and `Translate` a protein.

{dart} `Dna` makes a sequence of the letters, and `translate` a protein.

## Step 5: See what the protein does

It carries oxygen from the lungs to the rest of the body.

{r} `function` is a word of R itself, so write `entry[["function"]]`.

## Step 6: Change one base

In sickle cell disease, the `A` in the middle of codon 7 is a `T`. That one letter turns glutamic acid (`E`) into valine (`V`). Older books say position 6, because they don't count the `M` at the start.

## Step 7: See what Ensembl predicts

The same change, written as a place in the genome: chromosome 11, base 5,227,002, from `T` to `A`. It is `T` to `A` here and `A` to `T` in the gene, because the gene is on the reverse strand. Ensembl calls it a missense variant: it changes an amino acid. The effect is only “moderate”, as the prediction knows the kind of change and not the disease.

{c} One transcript after another is looked at, until it is the main one of step 2.

## Step 8: See what is known about that place

UniProt lists four variants at position 7. Two of them are called `rs334`, since that name stands for a place in the genome and not for one change. `SKCA` is sickle cell disease. One copy of the gene with this change protects against malaria, which is why it is common where malaria is.

## Step 9: Find its pathways

KEGG has the gene in two pathways, and one of them is malaria.

{javascript} KEGG answers with text, not JSON, so read it line by line.

## Step 10: See the structure, and the paper

Entry 2HBS in the Protein Data Bank is the structure of haemoglobin with the change. And in 1956 Vernon Ingram showed that the two forms of haemoglobin differ in one small piece. A year later he knew which amino acid it was.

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
