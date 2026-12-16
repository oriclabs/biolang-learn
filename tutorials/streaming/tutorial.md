# Streaming

A sequencing run can be larger than your computer's memory. You can still work with it if you never load it whole: take some reads, use them, let them go, and take the next ones. In six steps you go through a file in batches, stop early, and filter it into a new file.

## Data

The program reads [many_reads.fastq](https://raw.githubusercontent.com/oriclabs/biolang-samples/8854498818fe6c798ff0ca5b6f582634db53b953/data/many_reads.fastq), 20,000 made-up reads, about 3 MB. That is small enough to download, and the steps stay the same for a file of 100 GB. Save it in a folder `data`, beside the program. A file of your own works too, if its name in step 1 is changed, though the numbers below will be different.

## Installing

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

## Step 1: Open the file and take a few reads

Opening reads nothing yet. Each time you ask for reads, only those come from the file. The stream remembers its place, so the next read is the fourth.

{python} `bl.stream_take` gives a list of dicts.

{r} `bl$stream_take` gives a list with one list for each read. Write whole numbers as `3L`.

{javascript} A read is an object, with its letters in `seq`. BioLang keeps the stream until you call `dispose`.

{dotnet} `BatchesOf`, in the setup, gives one batch after another. A read is JSON.

{go} `must` and `inBatches` are in the setup. A read is a `map[string]any`.

{dart} `batchesOf`, in the setup, gives one batch after another. A read is a `Map`.

{c} C reads the file itself, four lines for each read, so it needs no stream. `next` and the other helpers are in the setup.

## Step 2: Go through the whole file in batches

Take 2,000 reads, add up what you need, and take the next 2,000 until none come. Only one batch is in memory at a time, so a longer file takes longer but needs no more memory.

{javascript} The generator `batchesOf` is used in every step after this one. Its `finally` also runs when a loop stops early. Results over 1 MB stay inside BioLang and come back as a handle, so keep the batches small enough: 2,000 reads of 75 bases are about half of that.

## Step 3: Does anything change along the file?

Reads are in the order the machine made them, so a change along the file can show a problem with the run. Here the quality stays the same, but the GC content climbs from 36% to 63%. In a real file that would be a reason to stop and look. These reads were made that way on purpose.

{c} One read is in memory at a time, so there are no batches, only a count up to 2,000.

## Step 4: Stop as soon as you have the answer

To find one read you don't have to read them all. When you stop asking, the rest of the file is never read.

{python} A stream also works in a `for` loop, one read at a time.

{r} R asks for 1,000 reads at a time here, because a call for every read would be slow.

{dotnet} `First` stops asking for batches when it has found its read.

{go} Return `false` to stop.

{dart} `break` ends the loop, and no more batches are read.

## Step 5: Keep the good reads, from file to file

Keep the reads with at least 60 bases and a mean quality of at least 25. They go straight into a new file, so even the result never has to fit in memory. A read that is too short is counted as short, whatever its quality.

{javascript} BioLang runs as WebAssembly here and cannot write files. So you check each batch, and Node adds the good reads to the file.

## Step 6: Check the new file

Read the new file back and compare: as many reads as you kept, and none shorter than 60 bases.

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
