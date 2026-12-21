# Attribution

**Workflow:** RNA-seq workflow: gene-level exploratory analysis and differential expression, the
Bioconductor workflow package rnaseqGene 1.34.0 (Bioconductor 3.22), by Michael I. Love, Simon
Anders, Vladislav Kim and Wolfgang Huber.
https://bioconductor.org/packages/release/workflows/html/rnaseqGene.html
Published as: Love MI, Anders S, Kim V and Huber W. RNA-Seq workflow: gene-level exploratory
analysis and differential expression. F1000Research 2015, 4:1070,
https://doi.org/10.12688/f1000research.7035.1

**Licence:** Artistic-2.0, https://opensource.org/license/artistic-2-0. This lesson is a
modified version: what changed is said below, and the original is at the address above.

**Changes:** the steps follow the workflow's section "Removing hidden batch effects" one by
one; the R reference is the workflow's own code, loading gse from data/ rather than from the
installed airway package, turning each surrogate variable and factor so that the first sample's
value is positive (their signs mean nothing, and the other programs turn theirs the same way),
saving the plots at the workflow's size and writing the tables the other programs save. The
text, the exercises, the BioLang code and the Python reference are ours.

**Data:** the summarized experiment of the airway data package 1.30.0 (Bioconductor 3.22;
LGPL), downloaded from Bioconductor and never copied here. The study: Himes BE and others,
"RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that
modulates cytokine function in airway smooth muscle cells", PLoS One 2014, 9(6):e99625,
https://doi.org/10.1371/journal.pone.0099625 (GEO GSE52778).

The methods, with sva 3.58.0, RUVSeq 1.44.0 and EDASeq 2.44.0 (Bioconductor 3.22;
Artistic-2.0) as the reference programs:

- Leek JT and Storey JD, "Capturing heterogeneity in gene expression studies by surrogate
  variable analysis", PLoS Genetics 2007, 3(9):1724-35,
  https://doi.org/10.1371/journal.pgen.0030161.
- Leek JT, "svaseq: removing batch effects and other unwanted noise from sequencing data",
  Nucleic Acids Research 2014, 42(21):e161, https://doi.org/10.1093/nar/gku864.
- Risso D, Ngai J, Speed TP and Dudoit S, "Normalization of RNA-seq data using factor analysis
  of control genes or samples", Nature Biotechnology 2014, 32(9):896-902,
  https://doi.org/10.1038/nbt.2931.
- Risso D, Schwartz K, Sherlock G and Dudoit S, "GC-content normalization for RNA-Seq data",
  BMC Bioinformatics 2011, 12:480, https://doi.org/10.1186/1471-2105-12-480.

Citation details were checked in PubMed.
