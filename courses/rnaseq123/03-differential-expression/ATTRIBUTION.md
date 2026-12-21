# Attribution

**Workflow:** RNA-seq analysis is easy as 1-2-3 with limma, Glimma and edgeR, the Bioconductor
workflow package RNAseq123 1.34.0 (Bioconductor 3.22), by Charity W. Law, Monther Alhamdoosh,
Shian Su, Xueyi Dong, Luyi Tian, Gordon K. Smyth and Matthew E. Ritchie.
https://bioconductor.org/packages/release/workflows/html/RNAseq123.html
Published as: Law CW, Alhamdoosh M, Su S, Dong X, Tian L, Smyth GK and Ritchie ME. RNA-seq
analysis is easy as 1-2-3 with limma, Glimma and edgeR. F1000Research 2016, 5:1408,
https://doi.org/10.12688/f1000research.9005.3

**Licence:** Artistic-2.0, https://opensource.org/license/artistic-2-0. This lesson is a
modified version: what changed is said below, and the original is at the address above.

**Changes:** the steps follow the workflow's section "Differential expression analysis" one by
one; the R reference is the workflow's own code, reading, filtering and normalising the counts
from data/ as the lessons before do, saving the figures at the workflow's sizes (the MD plot too)
and writing the tables the other programs save. Glimma's interactive MD page is drawn as one
picture of its view of the top gene. The text, the
exercises, the BioLang code and the Python reference are ours.

**Data:** the gene counts of GEO series GSE63310, downloaded from NCBI GEO and never copied
here. The study: Sheridan JM, Ritchie ME, Best SA, Jiang K, Beck TJ, Vaillant F, Liu K, Dickins
RA, Smyth GK, Lindeman GJ and Visvader JE, "A pooled shRNA screen for regulators of primary
mammary stem and progenitor cells identifies roles for Asap1 and Prox1", BMC Cancer 2015,
15:221, https://doi.org/10.1186/s12885-015-1187-z. The gene symbols and chromosomes: the
databases of the Bioconductor annotation packages org.Mm.eg.db 3.22.0 and
TxDb.Mmusculus.UCSC.mm10.knownGene (Artistic-2.0), downloaded from Bioconductor and never copied
here.

**Methods:** TMM is from Robinson MD and Oshlack A, "A scaling normalization method for
differential expression analysis of RNA-seq data", Genome Biology 2010, 11:R25,
https://doi.org/10.1186/gb-2010-11-3-r25. voom is from Law CW, Chen Y, Shi W and Smyth GK,
"voom: Precision weights unlock linear model analysis tools for RNA-seq read counts", Genome
Biology 2014, 15:R29, https://doi.org/10.1186/gb-2014-15-2-r29. The moderated t tests are from
Smyth GK, "Linear models and empirical bayes methods for assessing differential expression in
microarray experiments", Statistical Applications in Genetics and Molecular Biology 2004, 3:
Article3, https://doi.org/10.2202/1544-6115.1027. treat is from McCarthy DJ and Smyth GK,
"Testing significance relative to a fold-change threshold is a TREAT", Bioinformatics 2009,
25:765-771, https://doi.org/10.1093/bioinformatics/btp053. LOWESS is from Cleveland WS, "Robust
locally weighted regression and smoothing scatterplots", Journal of the American Statistical
Association 1979, 74:829-836, https://doi.org/10.1080/01621459.1979.10481038.

Citation details were checked in PubMed, except Cleveland's, which PubMed does not index.
