# Attribution

**Course:** Data Wrangling and Processing for Genomics (wrangling-genomics), Data Carpentry.
Edited by Josh Herr, Ming Tang, Lex Nederbragt and Fotis Psomopoulos, with the lesson's other
authors. https://datacarpentry.github.io/wrangling-genomics/ (doi 10.5281/zenodo.1064254,
https://doi.org/10.5281/zenodo.1064254), at commit d965cc44ece0804d9b74bdfbad6e2e840132acbb.

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ for the lesson text and
its files; the Carpentries' example programs are MIT.

**Changes:** the steps follow the course's episode "Variant Calling Workflow": the genome and
the small trimmed reads downloaded, the genome indexed and the reads of SRR2584866 aligned with
bwa, the alignments converted, sorted, counted and indexed with samtools, the variants called
with bcftools, filtered with vcfutils.pl and their transitions and transversions counted, and
the alignment viewed with samtools tview. The commands and versions are the course's; the tools
run in BioContainers images instead of on the course's cloud machine, and vcfutils.pl in a Perl
image, as the bcftools image has no Perl. IGV, a desktop program, is replaced by a drawing of
its tracks from the same files. The text, the exercises, the BioLang code and the code for the
other languages are ours; the course's figures (its workflow diagrams, the SAM format and the
IGV screenshot) are not copied.

**Tools:** bwa 0.7.17, Heng Li, https://github.com/lh3/bwa (GPL-3), described in Li and Durbin,
"Fast and accurate short read alignment with Burrows-Wheeler transform", Bioinformatics
25:1754-1760 (2009), https://doi.org/10.1093/bioinformatics/btp324 (PMID 19451168). samtools
1.9 and bcftools 1.8, https://www.htslib.org (MIT), described in Danecek and others, "Twelve
years of SAMtools and BCFtools", GigaScience 10:giab008 (2021),
https://doi.org/10.1093/gigascience/giab008 (PMID 33590861). Each runs from its BioContainers
image, https://biocontainers.pro, as do Perl 5.32 for vcfutils.pl, which comes with bcftools.
Rsamtools, GenomicAlignments, VariantAnnotation and Gviz (Bioconductor, Artistic-2.0) read the
files and draw the tracks in the R reference. BioLang's `pileup()` was written from samtools'
help and its output on test files, not from its source.

**Data:** the genome of Escherichia coli B str. REL606, GenBank CP000819.1 (assembly
GCA_000017985.1), from NCBI. The course's small trimmed reads, from its archive on figshare
(https://ndownloader.figshare.com/files/14418248): subsets of runs SRR2584863, SRR2584866 and
SRR2589044, sequenced by Tenaillon and others, "Tempo and mode of genome evolution in a
50,000-generation experiment", Nature 536:165-170 (2016), https://doi.org/10.1038/nature18959
(PMID 27479321). Both are downloaded from their sources, not copied here.
