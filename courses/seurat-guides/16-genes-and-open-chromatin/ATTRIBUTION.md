# Attribution

**Guide:** "Integrating scRNA-seq and scATAC-seq data", from the documentation of Seurat. By the Seurat authors (Satija Lab and collaborators).
https://satijalab.org/seurat/articles/atacseq_integration_vignette

**Licence:** MIT, as the repository https://github.com/satijalab/seurat says: Copyright (c) 2021 Seurat authors. The licence stands in [SEURAT_LICENSE.md](../SEURAT_LICENSE.md). `reference/seurat.R` follows the guide's own code.

**Changes:** The steps and their order are the guide's. The text, the tables, the exercises and the BioLang program are ours.

**Data:** linked, not copied.

- `data/pbmcMultiome.SeuratData_0.1.4.tar.gz`: genes and open chromatin of blood cells, from 10x Genomics, packed by the Satija Lab in SeuratData, CC BY 4.0. https://github.com/satijalab/seurat-data
- `data/pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz` and its index: the fragments of the same cells, from 10x Genomics, CC BY 4.0. https://www.10xgenomics.com/datasets
- `data/Homo_sapiens.GRCh38.86.gtf.gz`: the genes of Ensembl release 86. https://www.ensembl.org
