# Attribution

**Course:** Data Wrangling and Processing for Genomics (wrangling-genomics), Data Carpentry.
Edited by Josh Herr, Ming Tang, Lex Nederbragt and Fotis Psomopoulos, with the lesson's other
authors. https://datacarpentry.github.io/wrangling-genomics/ (doi 10.5281/zenodo.1064254,
https://doi.org/10.5281/zenodo.1064254), at commit d965cc44ece0804d9b74bdfbad6e2e840132acbb.

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ for the lesson text and
its files; the Carpentries' example programs are MIT.

**Changes:** the steps follow the course's episode "Automating a Variant Calling Workflow": its
read_qc.sh, FastQC on every untrimmed file with the summaries put together, and its
run_variant_calling.sh, the genome indexed once and the seven commands of the variant calling
workflow run in a loop over the small trimmed reads, then its exercise counting each sample's
variants. The shell scripts become functions in each language. FastQC runs on the computer; bwa,
samtools and bcftools run in BioContainers images instead of on the course's cloud machine, and
vcfutils.pl in a Perl image, as the bcftools image has no Perl. The course's metadata gives each
clone's generation. The text, the exercises, the BioLang code and the code for the other
languages are ours; nothing of the course's text is copied.

**Tools:** bwa 0.7.17, Heng Li, https://github.com/lh3/bwa (GPL-3), described in Li and Durbin,
"Fast and accurate short read alignment with Burrows-Wheeler transform", Bioinformatics
25:1754-1760 (2009), https://doi.org/10.1093/bioinformatics/btp324 (PMID 19451168). samtools
1.9 and bcftools 1.8, https://www.htslib.org (MIT), described in Danecek and others, "Twelve
years of SAMtools and BCFtools", GigaScience 10:giab008 (2021),
https://doi.org/10.1093/gigascience/giab008 (PMID 33590861). Each runs from its BioContainers
image, https://biocontainers.pro, as do Perl 5.32 for vcfutils.pl, which comes with bcftools.
FastQC 0.12.1, Simon Andrews, Babraham Bioinformatics
(https://www.bioinformatics.babraham.ac.uk/projects/fastqc/, GPL-3), run as a program by the R and
Python references; BioLang's `fastq_qc()` was written from its documentation and its output, not
from its source. VariantAnnotation (Bioconductor, Artistic-2.0) reads the variants in the R
reference.

**Data:** the reads of runs SRR2584863, SRR2584866 and SRR2589044 from the European Nucleotide
Archive, as in lesson 2, and the course's metadata table (Ecoli_metadata_composite.csv, CC BY 4.0).
Also the genome of Escherichia coli B str. REL606, GenBank CP000819.1 (assembly
GCA_000017985.1), from NCBI. The course's small trimmed reads, from its archive on figshare
(https://ndownloader.figshare.com/files/14418248): subsets of runs SRR2584863, SRR2584866 and
SRR2589044, sequenced by Tenaillon and others, "Tempo and mode of genome evolution in a
50,000-generation experiment", Nature 536:165-170 (2016), https://doi.org/10.1038/nature18959
(PMID 27479321). All are downloaded from their sources, not copied here.
