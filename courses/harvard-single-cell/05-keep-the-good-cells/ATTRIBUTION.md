# Attribution

**Course:** "Quality control analysis" and "Quality control analysis: answer key", from *Introduction to single-cell RNA-seq*. By the teaching team of the Harvard Chan Bioinformatics Core (HBC): Mary Piper, Meeta Mistry, Jihe Liu, William Gammerdinger, Noor Sohail and Radhika Khetani, with Lorena Pantano and others.
https://hbctraining.github.io/Intro-to-scRNAseq/

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. The programs in `code/` and `reference/` follow the course's own code and are under the MIT licence of this repository.

**Changes:** The steps, the limits, the R figures and the Python figures are the course's, and so is the exercise with the same figures after filtering. In Python the course keeps genes with ten molecules; we keep genes seen in ten cells, as its R code does. The text, the tables and the BioLang code are ours.

**Data:** linked, not copied.

- `data/ctrl_raw_feature_bc_matrix/barcodes.tsv.gz`: Barcodes, untreated cells.
- `data/ctrl_raw_feature_bc_matrix/features.tsv.gz`: Genes, untreated cells.
- `data/ctrl_raw_feature_bc_matrix/matrix.mtx.gz`: Counts, untreated cells.
- `data/stim_raw_feature_bc_matrix/barcodes.tsv.gz`: Barcodes, treated cells.
- `data/stim_raw_feature_bc_matrix/features.tsv.gz`: Genes, treated cells.
- `data/stim_raw_feature_bc_matrix/matrix.mtx.gz`: Counts, treated cells.
