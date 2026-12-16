# The databases tutorial with Bioconductor's Biostrings and KEGGREST, and the web
# addresses of the other databases: the expected output.
# https://biolang.dev/docs/tutorials/databases.html
suppressPackageStartupMessages({
  library(Biostrings)
  library(KEGGREST)
  library(jsonlite)
})
ask <- function(address) fromJSON(url(address, headers = c(Accept = "application/json")), simplifyVector = FALSE)
ncbi <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
summaries <- function(db, ids) {
  result <- ask(sprintf("%s/esummary.fcgi?db=%s&id=%s&retmode=json", ncbi, db, paste(ids, collapse = ",")))$result
  result[unlist(result$uids)]
}

# Step 1: the gene at NCBI
term <- URLencode("HBB[sym] AND human[orgn]", reserved = TRUE)
found <- ask(sprintf("%s/esearch.fcgi?db=gene&term=%s&retmax=5&retmode=json", ncbi, term))$esearchresult$idlist
for (gene in summaries("gene", found)) {
  cat(sprintf("%s %s %s %s\n", gene$uid, gene$name, gene$maplocation, gene$description))
}

# Step 2: its place in the genome, from Ensembl
gene <- ask("https://rest.ensembl.org/lookup/symbol/human/HBB")
transcript <- sub("[.].*", "", gene$canonical_transcript)
strand <- if (gene$strand == 1) "forward" else "reverse"
cat(sprintf("%s chromosome %s, %s strand\n", gene$id, gene$seq_region_name, strand))
cat(sprintf("main transcript %s\n", transcript))

# Step 3: the bases that code for the protein
cds <- DNAString(ask(sprintf("https://rest.ensembl.org/sequence/id/%s?type=cds", transcript))$seq)
cat(sprintf("%d bases %s ... %s\n", length(cds), subseq(cds, 1, 21), subseq(cds, -3)))

# Step 4: translate them, and compare with the protein in UniProt
protein <- subseq(translate(cds), 1, length(cds) / 3 - 1)
entry <- ask("https://rest.uniprot.org/uniprotkb/P68871.json")
same <- as.character(protein) == entry$sequence$value
cat(sprintf("%d amino acids %s same as UniProt: %s\n", length(protein), subseq(protein, 1, 10), if (same) "yes" else "no"))

# Step 5: what the protein does
cat(sprintf("%s, %s\n", entry$proteinDescription$recommendedName$fullName$value, entry$organism$scientificName))
role <- Find(function(comment) comment$commentType == "FUNCTION", entry$comments)
cat(sprintf("%s\n", role$texts[[1]]$value))

# Step 6: change one base, A to T, and translate again
changed <- replaceLetterAt(cds, 20, "T")
sickle <- translate(changed)
cat(sprintf("codon 7 %s to %s\n", subseq(cds, 19, 21), subseq(changed, 19, 21)))
cat(sprintf("amino acid 7 %s to %s\n", subseq(protein, 7, 7), subseq(sickle, 7, 7)))

# Step 7: what Ensembl predicts for the same change in the genome
variant <- ask(paste0("https://rest.ensembl.org/vep/human/hgvs/", URLencode("11:g.5227002T>A", reserved = TRUE)))[[1]]
for (effect in variant$transcript_consequences) {
  if (effect$transcript_id == transcript) {
    cat(sprintf("%s %s %s\n", variant$allele_string, paste(effect$consequence_terms, collapse = ", "), effect$impact))
  }
}

# Step 8: what UniProt knows about that place
for (feature in entry$features) {
  if (feature$type == "Natural variant" && feature$location$start$value == 7 && feature$location$end$value == 7) {
    cat(sprintf("%s\n", feature$description))
  }
}

# Step 9: the KEGG pathways the gene is in
for (pathway in sub("path:", "", keggLink("pathway", "hsa:3043"))) {
  cat(sprintf("%s %s\n", pathway, keggGet(pathway)[[1]]$NAME))
}

# Step 10: the structure of the changed protein, and the paper that found the difference
structure <- ask("https://data.rcsb.org/rest/v1/core/entry/2HBS")
cat(sprintf("%s, %s angstrom\n", structure$struct$title, structure$rcsb_entry_info$resolution_combined[[1]]))
paper <- summaries("pubmed", "13369537")[[1]]
cat(sprintf("%s %s: %s\n", paper$source, substr(paper$pubdate, 1, 4), paper$title))
