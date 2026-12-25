# Attribution

**Guide:** "Integrative analysis in Seurat v5", from the documentation of Seurat. By the Seurat authors (Satija Lab and collaborators).
https://satijalab.org/seurat/articles/integration

**Licence:** MIT, as the repository https://github.com/satijalab/seurat says: Copyright (c) 2021 Seurat authors. The licence stands in [SEURAT_LICENSE.md](../SEURAT_LICENSE.md). `reference/seurat.R` follows the guide's own code.

**Changes:** The steps and their settings are the guide's, with these changes. The types of the cells are the authors' own, not those of Azimuth. The guide's fourth and fifth method, FastMNN and scVI, are left out, and Harmony stands in the figures where the guide shows scVI. Its part on SCTransform is left to the lesson on integration with SCTransform. The text, the tables, the exercises and the BioLang program are ours.

**Data:** linked, not copied. Ding J and others (2020) Systematic comparison of single-cell and single-nucleus RNA-sequencing methods. Nature Biotechnology 38:737-746, https://doi.org/10.1038/s41587-020-0465-8

- `data/pbmcsca.SeuratData_3.0.0.tar.gz`: the cells, packed with their types by the Satija Lab in SeuratData, CC BY 4.0. https://github.com/satijalab/seurat-data
