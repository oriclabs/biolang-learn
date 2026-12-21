# Attribution

**Course:** Data Wrangling and Processing for Genomics (wrangling-genomics), Data Carpentry.
Edited by Josh Herr, Ming Tang, Lex Nederbragt and Fotis Psomopoulos, with the lesson's other
authors. https://datacarpentry.github.io/wrangling-genomics/ (doi 10.5281/zenodo.1064254,
https://doi.org/10.5281/zenodo.1064254), at commit d965cc44ece0804d9b74bdfbad6e2e840132acbb.

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ for the lesson text and
its files; the Carpentries' example programs are MIT.

**Changes:** the steps follow the course's episode "Assessing Read Quality": the first read
decoded by hand, FastQC run on every file into the course's folder, its reports read, drawn
and summarised, and the failures listed. The course's commands are shell commands, so both
references are ours, as are the text, the exercises, the BioLang code and the code for the
other languages.

**Tools:** FastQC 0.12.1, Simon Andrews, Babraham Bioinformatics,
https://www.bioinformatics.babraham.ac.uk/projects/fastqc/ (GPL-3), run by both references as a
program. fastqcr, Alboukadel Kassambara, https://cran.r-project.org/package=fastqcr (GPL-2),
reads FastQC's reports in the R reference. BioLang's `fastq_qc()` was written from FastQC's
documentation and from its output on test files, not from its source.

**Data:** the paired reads of runs SRR2584863, SRR2584866 and SRR2589044 from the European
Nucleotide Archive, the files the course uses. They were sequenced by Tenaillon and others,
"Tempo and mode of genome evolution in a 50,000-generation experiment", Nature 536:165-170
(2016), https://doi.org/10.1038/nature18959 (PMID 27479321).
