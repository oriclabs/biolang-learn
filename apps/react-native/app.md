# BioLang in a React Native app

**Where phones fit.** Phones do not run pipelines: whole genomes, large BAM files, RNA-seq, and anything that needs containers, Python or R stay on a computer, and a phone stops an app that uses too much memory. They fit where the work is away from a desk: small analyses beside a pocket sequencer such as Oxford Nanopore's MinION in the field, often with no internet; naming a species or a pathogen from a short sequence; quick sequence jobs at the lab bench; reading a QC report, a variant list or a gene's record; collecting case data during an outbreak; and analysing data that must not leave the device. The engine in the app is the one on the desktop, so an answer on the phone is the answer the lab gets.

The app is a React Native app in TypeScript. `@biolang/react-native` is a native module with the engine inside, the same JavaScript interface as the browser and Node packages. Each sample is the JavaScript sample of the desktop, with its files read and written through BioLang instead of Node's `fs`, which a phone does not have. The samples run on the JavaScript thread, so the screen stands still while one runs.

It runs 34 of the 46 samples of the BioLang samples repository, from every area: sequences, file formats, tables, statistics, plots, workflows, single cells and the core of the language. Run unattended, it shows the screens below in turn, and the same run on an Android emulator and an iPhone simulator took each picture.

Add the package to a React Native app of your own:

## Every sample, checked

The first screen checks the device, then runs every bundled sample and compares each output with the expected one: pass, pass within rounding, or the reason it failed, with the time it took. The device check shows the engine version, the ABI, how long a 1,000,000-element list and a 100,000-row table take to go into a session and back, and that a running eval can be stopped.

## Reading a FASTA file

Reads a FASTA file of sequences bundled with the app and reports each record's length and GC content. The same file and the same code run on the desktop. The sample is `formats/fasta`.

## Translating DNA

Transcribes and translates a coding sequence, finds the open reading frames and reads the codons. The sample is `sequences/translation`.

## Joining and pivoting tables

Joins two tables, pivots one longer and wider, and fills in missing values: table work that runs inside the engine, not in the app's language. The sample is `tables/joins_pivot_missing`.

## Descriptive statistics

Means, medians, spreads and quantiles of a set of measurements. The sample is `stats/descriptive`.

## Plots the engine draws

A histogram, box plots, a scatter plot with its fitted line and a heatmap. The engine writes each one as SVG and the app draws it with react-native-svg: no plotting library in the app. The sample is `visualization/plots`.

## A study's plots

The plots of a differential expression study, from its 325 KB results table: a histogram of p-values, a volcano plot, a heatmap and box plots, drawn the same way. The sample is `visualization/steroid_plots`.

## A protein network

Builds the network of p53's interactions from a table, then finds its hubs, the shortest paths and its connected parts. The sample is `workflows/graphs`.

## Gene set enrichment

Tests a list of genes for over-represented gene sets, with the hypergeometric test and adjusted p-values. The sample is `workflows/enrichment`.

## One result in full

The output of a small differential expression analysis next to the expected output, line for line. The sample is `workflows/diff_expr`.

## Build and run it

From a copy of the samples repository; `port_samples.py` copies the samples, their data and the expected outputs into the app first.
