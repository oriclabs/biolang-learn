# BioLang Learn

The source of [learn.biolang.dev](https://learn.biolang.dev/): courses, lessons and tutorials that do real
analyses in BioLang and in its SDKs for Python, R, JavaScript, .NET, Go, Dart and C, beside the original
tools (Bioconductor, Biopython and others) they are checked against.

Every result on a page comes from running the lesson's programs. Nothing is typed into a page by hand: code
is taken from the tested files, numbers and figures from `results.json`, which the runner writes.

## What is here

| Folder | Holds |
|---|---|
| `courses/<course>/` | A course: `course.json`, and one folder for each lesson, in order |
| `courses/<course>/<lesson>/` | `lesson.json` (facts and rules), `lesson.md` (the text), `code/` (BioLang and the SDKs), `reference/` (the original tools), `exercises.bl`, `ATTRIBUTION.md`, `results.json` and `figures/` (written by the runner) |
| `tutorials/<id>/` | A tutorial: `tutorial.json`, `tutorial.md`, `code/` (BioLang and the SDKs), `reference/` (the usual tools), `ATTRIBUTION.md`, `results.json` and `figures/` (written by the runner) |
| `apps/<id>/` | A phone-app lesson: `app.json` (the app, its package, its code at one commit, how it is built, its screens), `app.md` (the text), `screens/` and `results/` (from a run of the apps, see below) |
| `notebooks/<name>/` | A notebook lesson from biolang-lessons: `notebook.json`, `lesson/` (the lesson's own files, copied unchanged), `results.json` and `output/` (written by the runner) |
| `learn/build.mjs` | Writes the site |
| `learn/run.mjs` | Runs a lesson in every language and writes its `results.json` |
| `learn/run-tutorial.mjs` | Runs a tutorial in every language and writes its `results.json` |
| `learn/check.mjs` | Checks every lesson, tutorial and app lesson without running it |
| `learn/import-app-run.mjs` | Brings a run of the phone apps into the app lessons |
| `learn/test.mjs` | Tests the runner, the check and the builder |
| `learn/bln.mjs` | Makes each lesson and tutorial a BioLang notebook (`.bln`) |
| `learn/check-bln.mjs` | Runs each notebook and its BioLang program, and checks they give the same |
| `learn/projects/` | The project files each language's download needs |
| `learn/listed.json` | Entries that live elsewhere: tutorials, books, practice |
| `learn/design/` | The shared BioLang design, copied from biolang-website; do not edit it here |

No data is kept here. Each dataset in `lesson.json` names its source, size and SHA-256 checksum. The runner
downloads it into `~/.cache/biolang-learn` (or `BIOLANG_LEARN_DATA`), named by its checksum.

## Build and check

You need Node.js 22.

```sh
node --test learn/test.mjs          # the runner, the check and the builder
node learn/check.mjs                # every lesson, its rules and its stored results
node learn/design/check.mjs         # the shared design is intact
node learn/build.mjs learn/out      # the whole site, with drafts marked
```

Open `learn/out/index.html` in a browser.

The published site is built with `--released`:

```sh
node learn/check.mjs --released             # which lessons pass the release check
node learn/build.mjs learn/out --released   # pages only for those
```

The release check passes a lesson only when every program ran with the published BioLang version the lesson
is for (`biolang` in `lesson.json`), as the engine itself reports it, and with the published packages; when
its results are up to date with its programs, data, exercises, answers and rules; and when the last run found
no problem. A lesson that does not pass gets no page on the published site. Its course lists it as not
published yet.

## Run a lesson

```sh
node learn/run.mjs courses/<course>/<lesson> --all       # every language
node learn/run.mjs courses/<course>/<lesson> python r    # only these; the others keep their result while it is current
```

Each program runs in a new folder holding the lesson's download, with the install commands and the run
command its page shows. The tools come from the `PATH`, or from `BIOLANG_CLI`, `PYTHON`, `RSCRIPT`, `DART`,
`DESEQ2_RSCRIPT` and `PYDESEQ2_PYTHON`. Go needs `BIOLANG_LIBRARY` and C needs `BIOLANG_C_DIR` (the
unpacked BioLang C library); `CMAKE_ARGS` picks a CMake generator, such as `-G;MinGW Makefiles`.

To run with packages that are not published, set `BIOLANG_BUILD` to a name for them, and as needed
`BIOLANG_NPM` (a .tgz), `BIOLANG_NUGET` (a folder), `BIOLANG_DART` and `BIOLANG_GO` (the SDK folders).
Results of such a run are marked with that name: they pass `check.mjs`, but not the release check.

The runner exits with 1 when anything fails or differs without a reason. What it found is kept in
`results.json`, so the check fails too until the lesson runs cleanly.

## Add a course or a lesson

1. Make `courses/<course>/course.json` with `id`, `title` and `summary`.
2. Make a folder for each lesson, named `NN-what-it-asks`. Copy one of the existing lessons and change it:
   - `lesson.md`: the question, why it matters, the goal, then `## Step: <title>` sections. Each program
     marks the same steps with comments of the same titles.
   - `lesson.json` (schema 3): title, level, minutes, category (one of `learn/categories.json`), one to
     five tags, the source and its licence, each dataset with its URL and checksum, the programs with the
     command that runs each, the tables and checks that are compared, and for each reference tool every
     expected difference with its reason and the least share of rows that must still agree. With
     `"pairs": true` the page sets each step's pieces, the parts between blank lines, beside the same
     pieces of the other program, line for line; the check then wants every program to cut each step into
     as many pieces as BioLang.
     `"sameFiles"` names two references and the files both must write alike, byte for byte, as BioToolX and the
     original do; the page shows the checksums and how to compare them. `"show"` names the two programs the page
     opens with.
   - `ATTRIBUTION.md`: the source, its authors and licence, and what was changed.
3. Run it with `learn/run.mjs ... --all`, then `node learn/check.mjs`. Commit the programs, `results.json`
   and `figures/`, never data.

Only material under a licence that allows adapting it is used (see `LICENCES` in `learn/check.mjs`); every
lesson names its source and how to cite it.

## Tutorials

A tutorial is one short program, in BioLang and in each of its seven packages, with the same steps in the
tools most people use (Biopython, Bioconductor, SciPy and others) beside it. The programs come from
[biolang-samples](https://github.com/oriclabs/biolang-samples), at the commit `tutorial.json` names, and
mark their steps with `Step N:` comments; `tutorial.md` has the text, with a `## Step N: title` section
for each, and a paragraph that starts with `{python}` (or another program's id) is shown only to those who
read that language.

```sh
node learn/run-tutorial.mjs tutorials/<id> --all
```

runs every program from the tutorial's download, as the lesson runner does and with the same settings.
Each must print what BioLang prints: the same text, with numbers equal within the rounding of the less
precise one, as biolang-samples compares them. A package's figures must be BioLang's. BioLang also runs
once with a mark before each step, which gives the output each step shows on the page.

`learn/listed.json` lists the tutorials on the home page by their id (`"tutorial"`); while a tutorial has
no page on the published site, its entry links to where it was before, or, for a draft, is left out.

## Lessons as notebooks

Every lesson and tutorial is also a BioLang notebook, made when the site is built and put beside its page
(`lesson.bln`, or `<tutorial>.bln`), with a link under Files. It has the page's text and a cell for each step:
the BioLang program cut where the page cuts it. Its front matter lists the data as inputs, with the address,
size and SHA-256 the lesson gives (and for a file inside an archive, the archive and the file's path in it),
so `bl notebook prepare` or the notebook page's Data panel fetches it, and `lesson:` links back to the page,
which has the other languages, the references and the comparison. Exercises get an empty cell, and their
answers are shown but do not run.

Each reference program gets a notebook of its own beside the page, with the same text: Jupyter for Python
(`lesson-pydeseq2.ipynb`) and R Markdown for R (`lesson-bioconductor.Rmd`), which RStudio and Quarto run.
`learn/test.mjs` checks that every notebook's cells, put together, are its program, line for line, so
each one runs what `learn/run.mjs` tested.

```sh
node learn/check-bln.mjs                                    # every notebook
node learn/check-bln.mjs courses/<course>/<lesson> tutorials/<name> --write <folder>
```

The check runs each notebook with `bl notebook` and the lesson's program with `bl run`, each in a new folder
with the data. Every line the program prints must come out of the notebook in the same order (a notebook
may print more, as a cell shows its last value), and every file the program writes must be the same, byte
for byte. It needs a `bl` that knows notebook inputs inside archives (BioLang 1.10), from `BIOLANG_CLI` or
the `PATH`.

## App lessons

BioLang inside an app, one lesson for each app of
[biolang-samples](https://github.com/oriclabs/biolang-samples):

- web apps (`"kind": "web"` in `app.json`): the Shiny and Streamlit dashboards of its `apps/`, a section for
  each tab with a picture of it in a browser. Their pictures and results come from its "Web apps" workflow,
  which runs each app's tests and takes a picture of each tab in Chromium; the results are the checks the
  tests made.
- phone apps: the Flutter, React Native and .NET MAUI apps of its `mobile/`. Each runs the samples
  unattended and shows a list of screens in turn (`TOUR` in its `mobile/tools/port_samples.py`); the lesson
  has a section for each, with the picture of it on Android and on an iPhone. Their pictures and results
  come from its "Mobile apps" workflow, which runs every app on an Android emulator and an iOS simulator.

`node learn/import-app-run.mjs <run id>` downloads a run's artifacts with `gh`, copies `screen-<name>.png`
to `apps/<id>/screens/<system>-<name>.png` and `results.json` to `apps/<id>/results/<system>.json` (the
system is `web`, `android` or `ios`), and sets the lesson's commit to the one the run built. The check wants
every picture and every result, everything passing, from the BioLang the lesson names.

## Notebook lessons

The Studio lessons of [biolang-lessons](https://github.com/oriclabs/biolang-lessons), each a BioLang notebook
that adapts a chapter of an open textbook or course, get a page here with every cell and its result, and a
link that opens the lesson in Studio. `node learn/import-notebooks.mjs <biolang-lessons> <biolang-registry>`
copies each lesson the registry lists, at the commit and version the registry names, into
`notebooks/<name>/lesson/`; nothing in it is edited here. `node learn/run-notebook.mjs notebooks/<name>`
downloads its data, checks each file's SHA-256, and runs each notebook cell after cell in one `bl mcp`
session, as Studio does (`BIOLANG_CLI` names the `bl`).

Several lessons are under CC BY-NC or CC BY-NC-SA. They keep that licence: the check refuses a copied file
that differs from biolang-lessons (the attribution among them) and a licence it does not know how to show,
and the page shows the lesson's and its source's licences as given, what NonCommercial and ShareAlike ask,
and the whole attribution. Data is only linked to; a clause such as "data GPL-3" is about that data.

## Publishing

Pushes to `main` that touch `learn/`, `courses/`, `tutorials/` or `notebooks/` run `.github/workflows/learn-pages.yml`: the tests and
the check, then the `--released` build, then a deploy to the Cloudflare Pages project `biolang-learn`
(learn.biolang.dev). Pull requests run `.github/workflows/checks.yml`.

## Licence

The code is under the MIT licence (`LICENSE`). Each lesson adapts a course under its own licence, named in
its `ATTRIBUTION.md` and on its page, and each notebook lesson keeps the licence biolang-lessons gives it,
some NonCommercial; the course's authors do not endorse BioLang. The fonts in
`learn/design/fonts` are under the SIL Open Font License (`learn/design/fonts/LICENSE.txt`).
