# Attribution

**Guide:** "Differential expression testing", from the documentation of Seurat. By the Seurat authors (Satija Lab and collaborators).
https://satijalab.org/seurat/articles/de_vignette

**Licence:** MIT, as the repository https://github.com/satijalab/seurat says: Copyright (c) 2021 Seurat authors. The licence stands in [SEURAT_LICENSE.md](../SEURAT_LICENSE.md). `reference/seurat.R` follows the guide's own code.

**Changes:** The steps and the plots are the guide's. We draw the plots by donor below each other, and leave out the list of further tests at its end. The text, the tables, the exercises and the BioLang program are ours.

**Data:** linked, not copied. Kang HM and others (2018) Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. Nature Biotechnology 36:89-94, https://doi.org/10.1038/nbt.4042

- `data/ifnb.SeuratData_3.1.0.tar.gz`: the cells, packed with their types by the Satija Lab in SeuratData, CC BY 4.0. https://github.com/satijalab/seurat-data
- `data/ye1.ctrl.8.10.sm.best` and `data/ye2.stim.8.10.sm.best`: the donor of each cell, from the repository of the paper, https://github.com/yelabucsf/demuxlet_paper_code. It states no licence, so the files are only linked, as in Seurat's guide.
