# Attribution

**Workflow:** RNA-seq analysis is easy as 1-2-3 with limma, Glimma and edgeR, the Bioconductor
workflow package RNAseq123 1.34.0 (Bioconductor 3.22), by Charity W. Law, Monther Alhamdoosh,
Shian Su, Xueyi Dong, Luyi Tian, Gordon K. Smyth and Matthew E. Ritchie.
https://bioconductor.org/packages/release/workflows/html/RNAseq123.html Published as: Law CW,
Alhamdoosh M, Su S, Dong X, Tian L, Smyth GK and Ritchie ME. RNA-seq analysis is easy as 1-2-3
with limma, Glimma and edgeR. F1000Research 2016, 5:1408,
https://doi.org/10.12688/f1000research.9005.3

**Licence:** Artistic-2.0, https://opensource.org/license/artistic-2-0. This lesson is a
modified version: what changed is said below, and the original is at the address above.

**Changes:** the steps follow the workflow's section "Gene set testing with camera" one by one;
the R reference is the workflow's own code, reading, filtering, normalising and fitting the
counts from data/ as the lessons before do, reading the gene sets from the package's file in
data/, saving the barcode plot at the workflow's size and writing the tables the other programs
save. The text, the exercises, the BioLang code and the Python reference are ours.

**Data:** the gene counts of GEO series GSE63310, downloaded from NCBI GEO and never copied
here. The study: Sheridan JM, Ritchie ME, Best SA, Jiang K, Beck TJ, Vaillant F, Liu K, Dickins
RA, Smyth GK, Lindeman GJ and Visvader JE, "A pooled shRNA screen for regulators of primary
mammary stem and progenitor cells identifies roles for Asap1 and Prox1", BMC Cancer 2015,
15:221, https://doi.org/10.1186/s12885-015-1187-z. The gene sets: mouse_c2_v5p1.rda of the
RNAseq123 package, the c2 collection of MSigDB 5.1 with mouse Entrez IDs, as the Walter and
Eliza Hall Institute made them; downloaded from Bioconductor inside the package and never copied
here, and MSigDB's own terms apply to them (Subramanian A, Tamayo P, Mootha VK and others, "Gene
set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression
profiles", PNAS 2005, 102:15545-15550, https://doi.org/10.1073/pnas.0506580102). The mature
luminal sets of the barcode plot are from Lim E, Wu D, Pal B and others, "Transcriptome analyses
of mouse and human mammary cell subpopulations reveal multiple conserved genes and pathways",
Breast Cancer Research 2010, 12:R21, https://doi.org/10.1186/bcr2560.

**Methods:** TMM is from Robinson MD and Oshlack A, "A scaling normalization method for
differential expression analysis of RNA-seq data", Genome Biology 2010, 11:R25,
https://doi.org/10.1186/gb-2010-11-3-r25. voom is from Law CW, Chen Y, Shi W and Smyth GK,
"voom: Precision weights unlock linear model analysis tools for RNA-seq read counts", Genome
Biology 2014, 15:R29, https://doi.org/10.1186/gb-2014-15-2-r29. The moderated t tests are from
Smyth GK, "Linear models and empirical bayes methods for assessing differential expression in
microarray experiments", Statistical Applications in Genetics and Molecular Biology 2004, 3:
Article3, https://doi.org/10.2202/1544-6115.1027. camera is from Wu D and Smyth GK, "Camera: a
competitive gene set test accounting for inter-gene correlation", Nucleic Acids Research 2012,
40:e133, https://doi.org/10.1093/nar/gks461, with the normal deviates of Hill GW, "Algorithm
395: Student's t-distribution", Communications of the ACM 1970, 13:617-620.

Citation details were checked in PubMed, except Hill's, which PubMed does not index.
