# Hello Genomics

Your first steps in bioinformatics, in a language you already know. In ten short steps you go from one DNA sequence to a small report. You do not need to know any biology first, or any BioLang.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Create your first DNA sequence

Start with a short piece of DNA, its length, and what kind of molecule it is. BioLang knows DNA, RNA and protein apart, and refuses letters that are not DNA codes.

{python} A DNA sequence is a `bl.DNA`. Python's own `len()` works on it.

{r} `bl_dna()` makes a DNA sequence, and `bl$` is in front of every BioLang function.

{javascript} Function names are in camelCase here, so `gc_content` is `gcContent`. Putting a sequence in a template string gives its letters.

{dotnet} Function names are in PascalCase here, so `gc_content` is `GcContent`.

{go} Function names are in CamelCase here, so `gc_content` is `GcContent`. Each one returns a value and an error, which `must` checks.

{dart} Function names are in camelCase here, so `gc_content` is `gcContent`. A DNA sequence is a `Dna`.

{c} Every function is called by its name, with the arguments as JSON. The `DNA` macro from the setup writes a sequence in that form.

## Step 2: Base composition and GC content

Count each base, then find the GC content: the share of bases that are G or C. It is a number from 0 to 1. The AT content is what is left.

{python} `base_counts()` gives an ordinary dictionary and `gc_content()` an ordinary float.

{r} `base_counts()` gives an ordinary named list and `gc_content()` an ordinary number.

## Step 3: Reverse complement

The two strands of DNA run in opposite directions. The reverse complement is the other strand: each base swapped for its partner (A with T, C with G), read backwards. Doing it twice brings you back to the start.

{javascript} Two sequence objects are never `===`, so compare their letters.

{dotnet} `ReverseComplement` can return DNA or RNA, so it comes back as JSON. The small `Bases` function from the setup takes out the letters.

{go} `ReverseComplement` can return DNA or RNA, so its type is `any`.

{c} A value that came back can be passed on as it is, with `%s`.

## Step 4: Transcription: DNA to RNA

Transcription copies DNA into RNA, where U takes the place of T.

{dotnet} `Transcribe` always returns RNA, so its result has a type of its own and prints its letters.

## Step 5: Translation: RNA to protein

Translation reads the RNA three bases at a time. Each three, a codon, stands for one amino acid. It ends at the first stop codon, here UGA, which is not part of the protein.

## Step 6: Slicing

Take part of a sequence with a start and an end. Positions count from 0, and the end is left out, so 0 to 3 is the first codon.

{r} R normally counts from 1, but BioLang functions count from 0. The `L` in `5L` makes it a whole number.

## Step 7: Classifying a sequence

Use what you measured to make a decision. Genes usually start with the codon ATG, so check for that too.

## Step 8: Putting it together: a small report

Now a longer sequence. The report has its length, GC content and protein, where ATG appears, and a small bar chart of its bases. The sequence has 37 bases, so the last one is not a whole codon and is not translated.

{r} For the same reason, position 0 here is what R would call position 1.

## Step 9: Joining sequences

Build a sequence piece by piece.

{python} `concat()` joins two sequences and gives a new one.

{r} `concat()` joins two sequences and gives a new one.

{javascript} `concat()` joins two sequences and gives a new one.

{dotnet} `Concat` joins two sequences and gives a new one.

{go} `Concat` joins two sequences and gives a new one.

{dart} `concat()` joins two sequences and gives a new one.

## Step 10: A function of your own

Put the steps you repeat into a function, and use it on several sequences.

{c} The two functions this step uses, `gc_content` and `starts_with_atg`, are in the setup, above `main`.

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
