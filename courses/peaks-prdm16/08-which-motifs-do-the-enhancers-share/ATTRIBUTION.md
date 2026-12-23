# Attribution

**Course:** Introduction to Peak Analysis, Harvard Chan Bioinformatics Core. Heather Wick,
Upendra Bhattarai, Meeta Mistry and Will Gammerdinger. https://hbctraining.github.io/Intro-to-peak-analysis/

**Licence:** CC BY 4.0, https://creativecommons.org/licenses/by/4.0/ . The course's repository
is CC0 1.0 and its lesson pages say CC BY 4.0; we follow the stricter of the two.

**Changes:** the R code that prepares the regions follows the course's lesson 08, motif analysis. The course uses the web pages of STREME and
Tomtom; our R program runs the same two programs in a container, on chromosomes 1 to 3. The count of words, the look at other proteins, the logos,
the exercises, the text and the other programs are ours.

**Data:** the three WT peak files of the course's `Peak_analysis.zip` and its `STREME_Results.html`, as they are. The peaks come from GEO series
GSE111658 (Baizabal and others, "The Epigenetic State of PRDM16-Regulated Enhancers in Radial Glia Controls Cortical
Neuron Position", Neuron 2018, https://doi.org/10.1016/j.neuron.2018.04.033) with the nf-core/chipseq pipeline.
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111658

**Genome:** chromosomes 1 to 3 of the mouse genome mm10 (GRCm38), Genome Reference Consortium, from UCSC, free for any use.
https://hgdownload.soe.ucsc.edu/goldenPath/mm10/chromosomes/

**Genes:** Bioconductor's TxDb.Mmusculus.UCSC.mm10.knownGene (Artistic-2.0), made from UCSC's known genes.

**Known motifs:** HOCOMOCO v11, the core collection for the mouse (Kulakovskiy and others, Nucleic Acids Research 2018,
https://doi.org/10.1093/nar/gkx1106). Its site says: "distributed under WTFPL. If you prefer more standard licenses, feel free
to treat WTFPL as CC-BY." https://hocomoco11.autosome.org/

**Methods:** STREME (Bailey, Bioinformatics 2021, https://doi.org/10.1093/bioinformatics/btab203) and Tomtom (Gupta and others, Genome
Biology 2007, https://doi.org/10.1186/gb-2007-8-2-r24). BioLang's search and comparison are written from these papers. The R program runs MEME Suite 5.5.7, which is
free for non-profit use only; none of its code is here. The Python program uses memelite (MIT).
