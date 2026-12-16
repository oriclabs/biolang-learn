# Tumor scores

Two numbers say a lot about a tumor: how many of its short repeats have changed length, and how many mutations it has. In ten steps you work out both for two patients, from the reads and from a list of mutations. The patients are made up. These functions are for learning and research, and not for decisions about a real patient.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Find the short repeats

A repeat is a short piece written many times in a row, such as `CACACACACA`. The machinery that copies DNA easily slips on one, and normally a repair system corrects it. Where that repair is broken, as in Lynch syndrome and some tumors, the repeats change length. The reference here is 30 short pieces with one repeat each.

{python} A table from BioLang. `to_dicts` gives a list with one dict for each row.

{r} `bl$microsatellites` gives a data frame.

{go} `must`, `show` and `either` are in the setup.

{c} A value is JSON text. `call`, `part` and `field`, in the setup, ask for one and take it apart. A table goes from one call straight to the next.

## Step 2: See how long their units are

The repeated part, the unit, can be a single letter or a few. A single letter counts here from 10 copies on, and a longer unit from 5.

{javascript} `bl.col` gives one column as an array.

## Step 3: Compare the first tumor with blood

Your repeats may be longer or shorter than the reference, so a tumor is compared with the blood of the same person. For each repeat the reads are sorted by how long it is in them, and a test says whether tumor and blood differ. The score is the percentage that changed.

{python} `bl.msi_score` gives a dict. Its `sites` is a table with a row for each repeat.

{r} `bl$msi_score` gives a list. Its `sites` is a data frame with a row for each repeat.

{javascript} `bl.msiScore` gives an object. Its `sites` is a table with a row for each repeat.

{dotnet} `bl.MsiScore` gives JSON: `a["score"]` is a field.

{go} `MsiScore` gives a `map[string]any`.

{dart} `bl.msiScore` gives a map. Its `sites` is a table with a row for each repeat.

## Step 4: See what happened to them

The average length in the blood, and then in the tumor. All three became shorter. The averages are not whole numbers because the cells of a tumor don't all have the same length, and some of them are normal cells.

{javascript} `toRows` gives one object for each row.

{dotnet} `bl.Col` gives one column of a table.

{go} `Records` gives one map for each row.

## Step 5: Do the same for the second patient

None changed, so the repair works in this tumor.

## Step 6: Read the mutations

A MAF file has one line for each mutation, with the gene, what it does to the protein, and how many reads show it. This one has both tumors.

## Step 7: Count them for each million bases

The number of mutations alone says little: the more you read, the more you find. So it is divided by the size of the regions that were read, here 1.1 million bases. Only mutations in those regions that change a protein count.

## Step 8: Leave out the doubtful ones

A mutation seen in two reads of 200 may be an error of the machine. With at least 25 reads at the place, and the change in 5% of them, 12 of patient A's are gone and none of patient B's. The limits change the result, so always give them with the number.

{python} The options are a dict.

{r} The options are a list.

{dotnet} The options are a `JsonObject`.

{go} The options are a map.

{dart} The options are a map.

{c} The options are a JSON object.

## Step 9: Count the silent ones too

Some laboratories also count mutations that leave the protein as it is, because they come from the same errors. Their numbers are higher, so compare a tumor only with others that were counted the same way.

## Step 10: Put both together

Many changed repeats and many mutations often go together: when the repair is broken, errors stay everywhere. Such tumors often respond to drugs that help the immune system to see them. The limit of 10 for both scores is a common one, but a laboratory chooses its own with samples it knows.

## Want to know more?

- Next: [Tumor samples](https://www.biolang.dev/docs/bio/tumors.html), with every option of these functions.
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
