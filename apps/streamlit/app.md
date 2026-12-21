# BioLang in a Streamlit app

A Streamlit app on BioLang's Python package. It explores the results of a differential expression study: the airway study (Himes et al. 2014), in which airway smooth muscle cells were grown with and without the steroid dexamethasone, or a CSV of your own with `gene`, `log2fc` and `padj` columns. The sidebar sets how sure and how large a change must be; the counts of genes up and down follow, and five tabs show the rest. The tables stay BioLang tables: `filter_by`, `concat` and `arrange` do the work, and every plot is BioLang's SVG, shown with `st.image`. BioLang reads files by name, so an upload is saved to a temporary file first.

The same app is also written in R, as a [Shiny app](../shiny/index.html): the two give the same numbers, which are the desktop sample's.

Install the package:

## The volcano plot

Every gene, by how much it changes (the log2 fold change, across) and how sure the change is (the adjusted p-value, up). The genes that pass both cut-offs are coloured, up in red and down in blue, and the two cut-offs are drawn as lines; move a control and the plot is drawn again. BioLang's `volcano` draws it from the table, with `fc_threshold` and `p_threshold`.

## How much the genes change

A histogram of every gene's log2 fold change, and how many genes less than doubled or halved: most of them, which is why a volcano plot is mostly grey. BioLang's `histogram` draws it.

## The genes that pass

The genes that pass both cut-offs, the surest first, and a button to download them as CSV. BioLang filters the table, puts the genes that go up and down together and sorts them; the app only shows the result.

## The top genes in each sample

The 20 surest genes in each of the eight samples, as z-scores in a heatmap, and one gene's levels with and without the steroid as box plots with each sample's point. PER1, a gene the steroid is known to switch on, doubles: its median goes from 2.98 to 5.98.

## The reads of a FASTQ file

The same app reads a FASTQ file, the bundled one or one you pick: the number of reads and bases, the mean length and quality, from BioLang's `fastq_stats`, and a histogram of the read lengths.

## Build and run it

From a copy of the samples repository, whose `data/` folder has the study's results, the levels of its top genes and the reads.
