# Attribution

**Course:** RNA-seq analysis with Bioconductor (bioc-rnaseq), The Carpentries Incubator.
Maintained by Charlotte Soneson and Jenny Drnevich, written with the lesson's other
contributors. https://carpentries-incubator.github.io/bioc-rnaseq/

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ for the lesson text; the
Carpentries' example programs are MIT.

**Changes:** the steps follow the course's episode "Gene set enrichment analysis" one by one;
the R reference is the course's own code, building the experiment from the three files instead
of a saved one, reading MSigDB's hallmark file instead of the msigdb package, and leaving out
simplifyGO. The text, the exercises, the BioLang code and the code for the other languages are
ours.

**Data:** the counts, sample table and gene table of GEO series GSE96870, as the course's
repository (Bioconductor/bioconductor-teaching, `data/GSE96870`) holds them. The study:
Blackmore and others, "Influenza infection triggers disease in a genetic model of
experimental autoimmune encephalomyelitis", PNAS 2017, 114(30):E6107-E6116,
https://doi.org/10.1073/pnas.1620415114

**Gene sets:** Bioconductor's annotation packages org.Hs.eg.db, org.Mm.eg.db and GO.db
(release 3.22, Artistic-2.0), built from NCBI Gene and the Gene Ontology (CC BY 4.0). KEGG
pathways from KEGG's REST service, used under KEGG's terms for academic use. MSigDB's hallmark
sets of mouse (release 2025.1.Mm, CC BY 4.0): Liberzon and others, "The Molecular Signatures
Database Hallmark Gene Set Collection", Cell Systems 2015, 1(6):417-425,
https://doi.org/10.1016/j.cels.2015.12.004
