# Hello Genomics: the ten steps of the first BioLang tutorial, in Biostrings.
# https://biolang.dev/docs/tutorials/hello-genomics.html
suppressPackageStartupMessages(library(Biostrings))

# Biostrings keeps the kind in the class: DNAString, RNAString or AAString.
molecule_type <- function(s) {
  c(DNAString = "DNA", RNAString = "RNA", AAString = "Protein")[[class(s)[1]]]
}
gc_content <- function(s) as.numeric(letterFrequency(s, "GC") / letterFrequency(s, "ACGT"))
# BioLang translates the whole codons and stops at the first stop codon;
# Biostrings writes a stop as "*" and goes on, so the protein is cut there.
# no.init.codon = TRUE: a leading TTG or CTG is not turned into M.
translate_to_stop <- function(rna) {
  codons <- subseq(rna, start = 1, end = length(rna) %/% 3 * 3)
  AAString(sub("[*].*$", "", as.character(translate(codons, no.init.codon = TRUE))))
}
say <- function(...) cat(..., "\n", sep = "")

# Step 1: a DNA sequence
seq <- DNAString("ATGCGATCGATCGATCG")
say("sequence ", as.character(seq))
say("length ", length(seq))
say("type ", molecule_type(seq))

# Step 2: base composition and GC content
counts <- letterFrequency(seq, c("A", "C", "G", "T"))
cat(sprintf("base_counts A %d C %d G %d T %d\n",
            counts[["A"]], counts[["C"]], counts[["G"]], counts[["T"]]))
gc <- gc_content(seq)
cat(sprintf("gc_content %.4f\n", gc))
cat(sprintf("at_content %.4f\n", 1 - gc))

# Step 3: reverse complement, and back again
forward <- DNAString("ATGCGATCG")
revcomp <- reverseComplement(forward)
say("reverse_complement ", as.character(revcomp))
say("round_trip ", tolower(reverseComplement(revcomp) == forward))

# Step 4: transcription, DNA to RNA
rna <- RNAString(forward)
say("transcription ", as.character(rna))
say("type ", molecule_type(rna))

# Step 5: translation, up to the first stop codon
protein <- translate_to_stop(RNAString(DNAString("ATGGCTAGCAAATGA")))
say("translation ", as.character(protein))
say("type ", molecule_type(protein))

# Step 6: slices. R counts from 1 and includes the end.
say("first_five ", as.character(subseq(seq, start = 1, end = 5)))
say("rest ", as.character(subseq(seq, start = 6, end = length(seq))))
say("first_codon ", as.character(subseq(seq, start = 1, end = 3)))

# Step 7: classifying
gc <- gc_content(forward)
say("class ", if (gc > 0.6) "high GC" else if (gc > 0.4) "medium GC" else "low GC")
starts_with_atg <- function(s) tolower(subseq(s, start = 1, end = 3) == DNAString("ATG"))
say("starts_with_ATG ", starts_with_atg(forward))

# Step 8: a small report
gene <- DNAString("ATGGCTAGCAAATTTCCCGGGATCGATCGATCGATGA")
protein <- translate_to_stop(RNAString(gene))
starts <- start(matchPattern("ATG", gene)) - 1L  # counted from 0, as BioLang does
say("report length ", length(gene), " bp")
cat(sprintf("report GC %.2f%%\n", gc_content(gene) * 100))
say("report protein ", as.character(protein), " (", length(protein), " aa)")
say("report ATG sites [", paste(starts, collapse = ", "), "]")
counts <- letterFrequency(gene, c("A", "T", "G", "C"))
for (base in c("A", "T", "G", "C")) {
  say(base, " ", strrep("#", counts[[base]]), " (", counts[[base]], ")")
}

# Step 9: joining sequences
result <- DNAString("ATG")
for (codon in c("GCT", "TAA")) result <- xscat(result, DNAString(codon))
say("joined ", as.character(result))

# Step 10: a function of your own
classify_gc <- function(s) {
  gc <- gc_content(s)
  if (gc >= 0.6) "high" else if (gc >= 0.4) "medium" else "low"
}
for (letters in c("ATGCCCGGGAAATTT", "GGCGCGCGCGCGCGC", "AAATTTAAATTTAAAT")) {
  s <- DNAString(letters)
  say("summary length ", length(s), " GC ", classify_gc(s), " start ", starts_with_atg(s))
}
