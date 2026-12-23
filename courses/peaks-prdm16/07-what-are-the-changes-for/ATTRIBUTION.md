# Attribution

**Course:** Introduction to Peak Analysis, Harvard Chan Bioinformatics Core. Heather Wick,
Upendra Bhattarai, Meeta Mistry and Will Gammerdinger. https://hbctraining.github.io/Intro-to-peak-analysis/

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ . The course's repository
is CC0 1.0 and its lesson pages say CC BY 4.0; we follow the stricter of the two.

**Changes:** the steps, the figures and the R code follow the course (lesson 07, annotation and differential enrichment
analysis, and its answer key). The R code reads the sites from the course's files and saves its tables and figures. The last step,
which asks what sites drawn by chance would find, the exercises, the text and the other programs are ours.

**Data:** the course's `Peak_analysis.zip` (`dbObj.rds`) and `DiffBind.zip` (the two lists of sites), as they are. From GEO series
GSE111658 (Baizabal and others, "The Epigenetic State of PRDM16-Regulated Enhancers in Radial Glia Controls Cortical
Neuron Position", Neuron 2018, https://doi.org/10.1016/j.neuron.2018.04.033) with the nf-core/chipseq pipeline.
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111658

**Annotation:** Bioconductor 3.22's TxDb.Mmusculus.UCSC.mm10.knownGene, org.Mm.eg.db and GO.db (Artistic-2.0), made
from UCSC's known genes, NCBI Gene and the Gene Ontology (CC BY 4.0, http://geneontology.org).
