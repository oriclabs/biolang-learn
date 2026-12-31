# First steps with BioToolX

**The question.** You know SAMtools, BCFtools or BEDTools, or a guide tells you to use them. What
changes with BioToolX?

**Why it matters.** Those tools are separate programs, and most of them do not run on Windows.
BioToolX has their commands in one file for Windows, macOS and Linux.

**The goal.** Run the first commands, find help, join commands together, and treat many files at
once. Everything is also run with the original programs, so you can compare.

## What you will learn

- How a known command is written with BioToolX.
- How to look up what a command can do.
- How to join commands in any shell, and how to run one on many files.

## Data

Small public test files of the nf-core project.

| File | What it holds |
|---|---|
| `human1.bam`, `human2.bam` | reads of two samples on a part of chromosome 22 |
| `chr22.bed12` | nine genes of that part |

## Step: Is it there?

`biotoolx --version` tells the version. If the shell does not know the command, the folder of the
program is missing from the `PATH`.

## Step: Do I have to learn new commands?

No. Put `biotoolx` in front of the command you know; the options are the same, and so are the
results.

## Step: What can a command do?

`biotoolx help WORD` finds commands by what they do, and `--help` after a command lists its options.
If something needed is missing, the message says what.

## Step: How do commands work together?

The output of one command can be the input of the next. In quotes, BioToolX joins the commands
itself. That works the same in every shell, also in Windows PowerShell 5, whose own pipes damage BAM
files.

## Step: How do I run a command on many files?

`--each` runs a command once for each file, several at the same time, and `{name}` stands for the
name of the file. Started again, it skips results that are up to date. With the originals this takes
a loop.

If you would rather choose from menus, `biotoolx ui` shows all commands in the terminal, and
`biotoolx serve` does so in the browser. Your files stay on your computer.
