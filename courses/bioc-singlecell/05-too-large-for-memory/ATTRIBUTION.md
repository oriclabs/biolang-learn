# Attribution

**Course:** Introduction to single-cell analysis with Bioconductor (bioc-scrnaseq), The Carpentries
Incubator, by the lesson's authors and contributors. https://carpentries-incubator.github.io/bioc-scrnaseq/

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ for the lesson text; the
Carpentries' example programs are MIT.

**Changes:** the steps and the R code follow the course's episode "Working with large data". The
R reference builds the objects from the downloaded files itself, writes the .h5ad file with anndataR and writes
tables. The text, the other code and the exercises are ours.

**Data:** sample 5 of the wild-type chimeras, the control of the Tal1 chimera experiment, as the Bioconductor package MouseGastrulationData gives
them through ExperimentHub. The study: Pijuan-Sala and others, "A single-cell molecular map of mouse
gastrulation and early organogenesis", Nature 2019, 566:490-495, https://doi.org/10.1038/s41586-019-0933-9

The brain cells are 20,000 of the 1.3 million of 10x Genomics (E18 mouse), described in Zheng and others, "Massively parallel digital
transcriptional profiling of single cells", Nature Communications 2017, 8:14049, https://doi.org/10.1038/ncomms14049. The
Bioconductor package TENxBrainData gives them through ExperimentHub. 10x Genomics publishes its datasets under CC BY 4.0.

`krumsiek11.h5ad` comes with the Bioconductor package zellkonverter (MIT). It holds a simulation after Krumsiek and others,
"Hierarchical differentiation of myeloid progenitors is encoded in the transcription factor network", PLoS ONE 2011, 6:e22649.
