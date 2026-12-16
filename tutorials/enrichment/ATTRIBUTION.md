# Attribution

**Text:** the tutorial "Enrichment" of the BioLang documentation (https://www.biolang.dev/docs/tutorials/enrichment.html), by ORIC Labs, MIT.

**Programs:** `workflows/pathways` of biolang-samples, https://github.com/oriclabs/biolang-samples (MIT, ORIC Labs), at commit 8854498818fe6c798ff0ca5b6f582634db53b953. The C# program is its `Run()` written as a top-level program, as `dotnet run` needs.

**Data:** data/steroid_results.csv is the result of workflows/steroid_genes for every gene (the airway study, Himes et al. 2014, GEO series GSE52778), written by data/make_steroid_results.py with the gene symbols of the HGNC (CC0). data/reactome.gmt is ReactomePathways.gmt of Reactome version 98, unchanged (CC0). The test also works with any other GMT file.
