# Tools from BioContainers

Most bioinformatics tools are command-line programs, and installing them is often the hardest part. [BioContainers](https://biocontainers.pro) packs each one, at every version, into a container image: a small, complete system with the tool already installed. In seven steps your program finds two tools there, seqkit and samtools, pulls the versions it names, runs them on a few hundred SARS-CoV-2 reads, and checks what they say against reading the same files directly.

**Docker is required.** The tools run in containers on your computer, so Docker must be installed and running before you start: [Docker Desktop](https://docs.docker.com/get-started/get-docker/) on Windows and macOS, Docker Engine on Linux. Podman works too, and BioLang and its SDKs also use Singularity or Apptainer, as on many clusters. You also need the internet, to ask the registry and pull the images: about 60 MB the first time.

## Installing

Start Docker first. `docker version` should show a Server part; if it says it cannot connect, Docker is installed but not running.

{python} If `pip` stops with *externally-managed-environment*, as on recent Linux and Homebrew, first run `python3 -m venv venv` and `source venv/bin/activate`.

{dotnet} If `dotnet restore` stops with `401 (Unauthorized)`, your computer also has a private NuGet source, for example from work. Run `dotnet new nugetconfig` in this folder, so that this project uses only nuget.org, and then `dotnet restore` again.

{dart} Dart may write `Running build hooks...` in front of the first line. That is Dart getting the engine ready, not part of the program.

{bioconductor} Bioconductor has no functions for containers, so this program runs `docker` with `system2`, asks Quay with `jsonlite`, and reads the files with Biostrings and Rsamtools.

## Data

Two small files from nf-core's test data, the files its pipelines are tested with: 100 reads of SARS-CoV-2 in a FASTQ file, and 200 reads aligned to the virus's genome in a BAM file.

## Step 1: Find a container runtime

A container runtime starts containers: Docker, Podman, Singularity or Apptainer. The program takes the first one that works, and stops with a plain message when there is none.

{python} `bl.container_available()` gives a dict; its `runtime` is `None` without one.

{r} `bl$container_available()` gives a list; its `runtime` is `NULL` without one.

{javascript} The JavaScript package runs in WebAssembly, which cannot start programs. So Node runs `docker` itself with `execFileSync`, and `docker version` tells whether it works.

{dotnet} `bl.ContainerAvailable()` gives a JSON object.

{go} `must` is in the setup. `ContainerAvailable` gives a `map[string]any`.

{c} The answers are JSON text. `call` and `text_of`, in the setup, ask and take one field out.

{bioconductor} `Sys.which` finds the program, and `system2(runtime, "version")` tells whether it works.

## Step 2: Find the tools, and the versions this tutorial uses

The images are on Quay, under `biocontainers`. Each tool has one image for each version, named by the tool's version and a build: `2.14.0--hb192632_0` is seqkit 2.14.0, first build. Naming the version makes the result the same every time; a newer version could count differently. The description is Markdown, so the program prints only its line that says what the tool does.

{javascript} The package cannot ask Quay, so `fetch` does. `?includeTags=true` gives the versions with the description.

{bioconductor} `fromJSON` asks Quay. `names(info$tags)` are the versions.

## Step 3: Pull the images

Pulling downloads an image once and keeps it. Docker prints its own lines as it does: the first time, one for each layer it downloads; after that, *Image is up to date*. The lines shown here are of a run with the images already pulled.

{javascript} `docker pull`, with Docker's lines going straight to the screen.

{bioconductor} `system2(runtime, c("pull", image))` lets Docker print to the screen.

## Step 4: Run seqkit on the reads

The folder you run the program in is mounted at `/data` in the container, and the tool starts there, so `data/test_1.fastq.gz` is the same file inside and out. `seqkit stats -T -a` writes a header line and a line of numbers, separated by tabs: the program takes the fields it needs by name.

{python} `run["stdout"]` is what the tool printed. `dict(zip(head, row))` pairs each name with its number.

{r} `run$stdout` is what the tool printed.

{javascript} `docker run --rm -v <folder>:/data -w /data`, as BioLang does it.

{bioconductor} `read.delim` reads seqkit's two lines as a table.

## Step 5: Check it against reading the file directly

100 reads, 13,897 bases, GC 39.07%: reading the FASTQ file directly gives the same numbers as seqkit. Checking one tool against another reading is how you catch a wrong file, a wrong option, or a version that counts differently.

{biolang} `read_stats` reads the file once and gives the counts, the lengths and the GC content.

{javascript} The package has no `read_stats`, so the numbers come from `readFastq`'s table: `col`, `sum`, `min`, `max` and `gcContent`.

{bioconductor} `readDNAStringSet(..., format = "fastq")` reads the reads; `width` and `letterFrequency` give the lengths and the GC.

## Step 6: Run samtools on the alignments, and check it too

`samtools flagstat` counts the reads by their flags: of 200, 197 are mapped to the genome, and 192 are properly paired with their mate. Reading the BAM file directly gives the same three counts.

{biolang} `flagstat(read_bam(...))` counts the same flags.

{go} `Flagstat` and `ReadBam`.

{javascript} The package reads BAM files: `bl.flagstat(bl.readBam(...))`.

{bioconductor} `countBam` with `scanBamFlag` counts all reads, the mapped ones (`isUnmappedQuery = FALSE`) and the properly paired ones.

## Step 7: Save what the tools found

A small table of what each tool said, in `out/`, to keep with the results of an analysis.

{go} A Go map has no order, so the table is made with its columns named: `biolang.Table{Columns: ..., Rows: ...}`.

{javascript} The rows are written as CSV text, and BioLang reads them back.

## Want to know more?

- [The container functions](https://www.biolang.dev/docs/builtins/containers.html): search, pull, run and list images.
- [BioContainers](https://biocontainers.pro): the images, and how they are made from Bioconda.
- [More tutorials](https://learn.biolang.dev/), each in every language.

{python} [The Python guide](https://www.biolang.dev/docs/tools/python.html): values, errors and a small analysis.

{r} [The R guide](https://www.biolang.dev/docs/tools/r.html): values, errors and a small analysis.

{javascript} [The JavaScript guide](https://www.biolang.dev/docs/tools/javascript.html): values, errors and a small analysis.

{dotnet} [The .NET guide](https://www.biolang.dev/docs/tools/dotnet.html): values, errors and a small analysis.

{go} [The Go guide](https://www.biolang.dev/docs/tools/go.html): values, errors and a small analysis.

{dart} [The Dart guide](https://www.biolang.dev/docs/tools/dart.html): values, errors and a small analysis.

{c} [The C guide](https://www.biolang.dev/docs/tools/c.html): values, errors and a small analysis.
