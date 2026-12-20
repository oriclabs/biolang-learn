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

**Changes:** the steps follow the workflow's section "Plotting results" one by one; the R
reference is the workflow's own code, loading gse from data/ rather than from the installed
airway package, saving each plot at the workflow's size and the tables the other programs
save, and calling set.seed(1) first so that plotCounts spreads its points the same way each
run. The text, the exercises, the BioLang code and the Python reference are ours.

**Data:** the summarized experiment of the airway data package 1.30.0 (Bioconductor 3.22;
LGPL), downloaded from Bioconductor and never copied here. The study: Himes BE and others,
"RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that
modulates cytokine function in airway smooth muscle cells", PLoS One 2014, 9(6):e99625,
https://doi.org/10.1371/journal.pone.0099625 (GEO GSE52778).
