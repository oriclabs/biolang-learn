# Why the numbers differ

Measured on 16 December 2026 with DESeq2 1.50.2, PyDESeq2 0.7.0 and BioLang built from
course-parts-brs at 3b416f25, whose search for each gene's dispersion is DESeq2's.

`likelihood.py` asks, for every gene where two programs estimate a different variation (dispersion),
which value fits the counts better. All three programs maximise the same Cox-Reid adjusted likelihood.

| Compared with | Genes the same to 3 digits | Different | BioLang fits better | The other fits better |
|---|---|---|---|---|
| DESeq2 | 19,687 | 61 | 47 | 9 |
| PyDESeq2 | 14,187 | 5,561 | 15 | 4,918 |

DESeq2 and BioLang stop the search for each gene at the same point, before the top of the
likelihood; PyDESeq2 goes on to the top, so its value fits better for most genes where it differs.
For 54 of the 61 genes where BioLang and DESeq2 differ, DESeq2's search did not settle and it took
a value from a coarse grid. For the remaining genes in each row (5 and 628) the two values fit
equally well, to 0.000001: the likelihood is flat there, and the two searches stop at different
points of the same height.

The input files were the gene-wise estimates of lesson 3's programs (`gene_dispersion` in their
`dispersions.csv`), given to `likelihood.py` as the columns gene and dispersion.

For the likelihood ratio test, 1,500 genes were solved again with SciPy, with DESeq2's dispersions
(measured on 15 December 2026). The median distance from that value is 7e-12 for BioLang and 0.007
for DESeq2, and 434 of DESeq2's 19,748 statistics are negative; the rerun of 16 December gives the
same 434.
