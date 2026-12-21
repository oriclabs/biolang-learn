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

**Changes:** the steps follow the workflow's section "Annotating and exporting results" one
by one; the R reference is the workflow's own code, loading gse from data/ rather than from the
installed airway package, running the write.csv the workflow leaves unrun, with the column
names the other programs use, saving the Gviz plot at the workflow's size and writing the
tables the other programs save. The text, the exercises, the BioLang code and the Python
reference are ours.

**Data:** the summarized experiment of the airway data package 1.30.0 (Bioconductor 3.22;
LGPL), downloaded from Bioconductor and never copied here. The study: Himes BE and others,
"RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that
modulates cytokine function in airway smooth muscle cells", PLoS One 2014, 9(6):e99625,
https://doi.org/10.1371/journal.pone.0099625 (GEO GSE52778).

The gene names come from org.Hs.eg.db 3.22.0 (Bioconductor 3.22; Artistic-2.0), Marc Carlson,
"Genome wide annotation for Human", downloaded from Bioconductor and never copied here. The
shrunken changes use apeglm's prior: Zhu A, Ibrahim JG and Love MI, "Heavy-tailed prior
distributions for sequence count data: removing the noise and preserving large differences",
Bioinformatics 2018, https://doi.org/10.1093/bioinformatics/bty895. The
genome tracks are drawn as Gviz draws them: Hahne F and Ivanek R, "Visualizing Genomic Data
Using Gviz and Bioconductor", in Statistical Genomics: Methods and Protocols (Springer,
2016), 335-351,
https://doi.org/10.1007/978-1-4939-3578-9_16.
