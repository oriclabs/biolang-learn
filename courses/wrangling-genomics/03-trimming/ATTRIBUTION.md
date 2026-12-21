# Attribution

**Course:** Data Wrangling and Processing for Genomics (wrangling-genomics), Data Carpentry.
Edited by Josh Herr, Ming Tang, Lex Nederbragt and Fotis Psomopoulos, with the lesson's other
authors. https://datacarpentry.github.io/wrangling-genomics/ (doi 10.5281/zenodo.1064254,
https://doi.org/10.5281/zenodo.1064254), at commit d965cc44ece0804d9b74bdfbad6e2e840132acbb.

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ for the lesson text and
its files; the Carpentries' example programs are MIT.

**Changes:** the steps follow the course's episode "Trimming and Filtering": the Nextera
adapters copied next to the reads, one pair trimmed, then every pair in a loop, the trimmed
files moved to their own folder, and FastQC run on them, the course's bonus exercise. The
course's commands are shell commands, so both references are ours, as are the text, the
exercises, the BioLang code and the code for the other languages.

**Tools:** Trimmomatic 0.39, Anthony Bolger, Marc Lohse and Björn Usadel,
https://github.com/usadellab/Trimmomatic (GPL-3), run by both references as a program; it is
described in Bolger, Lohse and Usadel, "Trimmomatic: a flexible trimmer for Illumina sequence
data", Bioinformatics 30:2114-2120 (2014), https://doi.org/10.1093/bioinformatics/btu170
(PMID 24695404). FastQC 0.12.1, Simon Andrews, Babraham Bioinformatics,
https://www.bioinformatics.babraham.ac.uk/projects/fastqc/ (GPL-3), run by both references.
fastqcr, Alboukadel Kassambara, https://cran.r-project.org/package=fastqcr (GPL-2), reads
FastQC's reports in the R reference. BioLang's `trim_fastq()` and `fastq_qc()` were written
from the tools' manuals, the paper and their output on test files, not from their source.

**Data:** the paired reads of runs SRR2584863, SRR2584866 and SRR2589044 from the European
Nucleotide Archive, the files the course uses. They were sequenced by Tenaillon and others,
"Tempo and mode of genome evolution in a 50,000-generation experiment", Nature 536:165-170
(2016), https://doi.org/10.1038/nature18959 (PMID 27479321). The adapter files are
Trimmomatic's own, from its repository at version 0.38, the one the course installs; they are
downloaded from there, not copied here.
