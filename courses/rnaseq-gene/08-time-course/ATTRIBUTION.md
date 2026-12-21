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

**Changes:** the steps follow the workflow's section "Time course experiments" one by one; the
R reference is the workflow's own code, loading fission from data/ rather than from the
installed fission package, with stat_summary's argument fun.y renamed fun as ggplot2 3.4 renamed
it, saving the plots at the workflow's size and writing the tables the other programs save. The
text, the exercises, the BioLang code and the Python reference are ours.

**Data:** the summarized experiment of the fission data package 1.30.0 (Bioconductor 3.22;
LGPL), by Michael Love, downloaded from Bioconductor and never copied here. The study: Leong HS,
Dawson K, Wirth C, Li Y, Connolly Y, Smith DL, Wilkinson CR and Miller CJ, "A global non-coding
RNA system modulates fission yeast protein levels in response to stress", Nature Communications
2014, 5:3947, https://doi.org/10.1038/ncomms4947 (GEO GSE56761).

Citation details were checked in PubMed.
