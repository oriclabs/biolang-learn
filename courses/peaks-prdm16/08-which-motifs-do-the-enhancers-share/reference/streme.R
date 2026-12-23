# The course's code for the regions, then STREME and Tomtom themselves instead of their web pages. They run in the
# MEME Suite's own container, so Docker or Podman must be running. STREME takes half an hour.
suppressPackageStartupMessages({library(GenomicRanges); library(GenomeInfoDb); library(ChIPpeakAnno); library(ChIPseeker)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(Biostrings); library(ggplot2); library(ggseqlogo)})

# Find the regions that at least two replicates share.
files <- paste0("data/WT_H3K27ac_ChIPseq_REP", 1:3, "_peaks.narrowPeak")
wt <- suppressWarnings(lapply(files, toGRanges, format = "narrowPeak", header = FALSE))
REP1 <- wt[[1]]; REP2 <- wt[[2]]; REP3 <- wt[[3]]
olaps_wt <- suppressWarnings(findOverlapsOfPeaks(REP1, REP2, REP3, connectedPeaks = "merge"))
wt_consensus <- olaps_wt$mergedPeaks
shared <- length(wt_consensus)
wt_consensus <- wt_consensus[width(wt_consensus) <= 1000]
wt_consensus <- keepStandardChromosomes(wt_consensus, pruning.mode = "coarse")
cat(sprintf("shared %d, short ones on chromosomes %d\n", shared, length(wt_consensus)))

# Leave out the promoters.
annot <- annotatePeak(wt_consensus, tssRegion = c(-3000, 3000), TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene, verbose = FALSE)
df <- data.frame(annot@anno)
non_promoter_df <- df[-grep("Promoter", df$annotation), ]
# The starts are those of the BED files, counted from 0, though GRanges takes them as counted from 1.
cat(sprintf("outside promoters %d, %d bases\n", nrow(non_promoter_df), sum(non_promoter_df$end - non_promoter_df$start)))

# Read their sequences.
genome <- do.call(c, lapply(paste0("data/chr", 1:3, ".fa.gz"), readDNAStringSet))
some <- non_promoter_df[non_promoter_df$seqnames %in% names(genome), ]
sequences <- subseq(genome[as.character(some$seqnames)], some$start + 1, some$end)
names(sequences) <- paste0(some$seqnames, ":", some$start, "-", some$end)
writeXStringSet(sequences, "regions.fa")
cat(sprintf("sequences %d, %d bases\n", length(sequences), sum(width(sequences))))

# Look for motifs that shuffled sequences do not have.
runtime <- Sys.getenv("CONTAINER", "docker")
meme <- function(...) stopifnot(system2(runtime, c("run", "--rm", "-v", shQuote(paste0(getwd(), ":/work")), "-w", "/work",
  "memesuite/memesuite:5.5.7", ...), stdout = FALSE, stderr = FALSE) == 0)
# The options of the course's report; STREME leaves out sequences at random beyond 4 million bases.
meme("streme", "--oc", "streme", "--dna", "--totallength", "4000000", "--time", "14400", "--minw", "8", "--maxw", "15",
     "--thresh", "0.05", "--align", "center", "--p", "regions.fa")
report <- function(file) {
  page <- paste(readLines(file, warn = FALSE), collapse = "\n")
  jsonlite::fromJSON(sub("(?s)\n    </script>.*", "", sub("(?s).*?var data = ", "", page, perl = TRUE), perl = TRUE) |> sub(pattern = ";\\s*$", replacement = ""),
                     simplifyVector = FALSE)
}
found <- report("streme/streme.html")$motifs
number <- function(x) as.numeric(sub("e([+-])0*(\\d)", "e\\1\\2", x))
name <- sapply(found, function(m) sub(".*-", "", m$id)); e_value <- sapply(found, function(m) number(m$test_evalue))
cat(sprintf("motifs %d, with an E-value below 0.05 %d\n", length(found), sum(e_value < 0.05)))
for (m in found[e_value < 0.05]) cat(sprintf("%s: %d regions, held out %d against %d, E-value %s\n",
  sub(".*-", "", m$id), m$npassing, m$test_pos_count, m$test_neg_count, m$test_evalue))

# Compare the motifs with those of known proteins.
known <- "data/HOCOMOCOv11_core_MOUSE_mono_meme_format.meme"
tomtom <- function(motifs, out) {
  meme("tomtom", "-oc", out, "-dist", "ed", "-min-overlap", "1", "-evalue", "-thresh", "1000", motifs, known)
  t <- read.delim(paste0(out, "/tomtom.tsv"), comment.char = "#")
  t[order(t$p.value), ]
}
matches <- tomtom("streme/streme.txt", "tomtom")
protein <- function(x) sub("_.*", "", x)
fits <- function(p) { t <- matches[protein(matches$Target_ID) == p, ]; t[1, ] }
ebox <- fits("NDF1")
best <- head(matches[matches$Query_ID == ebox$Query_ID, ], 5)
cat(sprintf("%s is like %s\n", ebox$Query_ID, paste0(protein(best$Target_ID), " (", signif(best$E.value, 2), ")", collapse = ", ")))

# Draw the motif above the proteins it fits.
lines <- readLines(known)
profile <- function(id) {
  at <- grep(paste0("^MOTIF ", id), lines, fixed = FALSE)
  w <- as.integer(sub(".* w= *(\\d+).*", "\\1", lines[at + 1]))
  t(as.matrix(read.table(text = lines[at + 1 + seq_len(w)])))
}
turned <- function(m) m[4:1, ncol(m):1]
stack <- function(motif, title, hits) {
  first <- min(0, -hits$Optimal_offset)
  rows <- c(list(cbind(matrix(0.25, 4, -first), motif)), lapply(seq_len(nrow(hits)), function(i) {
    m <- profile(hits$Target_ID[i]); if (hits$Orientation[i] == "-") m <- turned(m)
    cbind(matrix(0.25, 4, -hits$Optimal_offset[i] - first), m)
  }))
  wide <- max(sapply(rows, ncol))
  rows <- lapply(rows, function(m) { m <- unname(cbind(m, matrix(0.25, 4, wide - ncol(m)))); rownames(m) <- c("A", "C", "G", "T"); m })
  names(rows) <- c(title, paste0(protein(hits$Target_ID), ", E-value ", signif(hits$E.value, 2)))
  ggseqlogo(rows, ncol = 1) + theme(legend.position = "none") + ylim(0, 2)
}
of_course <- c("NDF1", "ATOH1", "OLIG2")
hits <- function(t) t[protein(t$Target_ID) %in% of_course, ]
pwm <- function(m) sapply(m$pwm, unlist)
mine <- found[[match(ebox$Query_ID, sapply(found, `[[`, "id"))]]
save <- function(plot, file, width, height) { svg(file, width = width / 100, height = height / 100); print(plot); invisible(dev.off()) }
save(stack(pwm(mine), paste("Found here:", mine$id), hits(matches[matches$Query_ID == ebox$Query_ID, ])), "ebox.svg", 700, 760)

# Count the words of the E-box.
mixed <- universalmotif::shuffle_sequences(sequences, k = 3, method = "euler", rng.seed = 1)
boxes <- c("CAGATG", "CAGCTG", "CAAATG", "CAACTG", "CAAGTG", "CACATG", "CAGGTG", "CACGTG", "CATATG", "CAATTG")
having <- function(s, w) sum(vcountPattern(w, s) + vcountPattern(reverseComplement(DNAString(w)), s) > 0)
words <- data.frame(word = boxes, regions = sapply(boxes, having, s = sequences), shuffled = sapply(boxes, having, s = mixed))
words$ratio <- words$regions / words$shuffled
with(words, cat(sprintf("%s: %d regions, %d shuffled, %.2f\n", word, regions, shuffled, ratio), sep = ""))

# Find what fits other proteins of the cortex.
proteins <- c("NDF1", "ATOH1", "OLIG2", "SOX4", "RFX2", "PO2F2", "NFIC", "LHX2")
factors <- do.call(rbind, lapply(proteins, function(p) {
  f <- fits(p); m <- found[[match(f$Query_ID, sapply(found, `[[`, "id"))]]
  data.frame(protein = p, motif = sub(".*-", "", m$id), regions = m$npassing, enriched = number(m$test_evalue), fit = f$E.value)
}))
for (i in seq_along(proteins)) with(factors[i, ], cat(sprintf("%s: %s, E-value of the fit %.2g, of the motif %.2g\n", protein, motif, fit, enriched)))
others <- lapply(c("SOX4", "RFX2", "PO2F2", "NFIC"), function(p) { m <- pwm(found[[match(fits(p)$Query_ID, sapply(found, `[[`, "id"))]]); rownames(m) <- c("A", "C", "G", "T"); m })
names(others) <- paste0("Like ", c("SOX4", "RFX2", "PO2F2", "NFIC"), ", in ", factors$regions[match(c("SOX4", "RFX2", "PO2F2", "NFIC"), factors$protein)], " regions")
save(ggseqlogo(others, ncol = 2) + theme(legend.position = "none"), "others.svg", 900, 440)

# Ask the same of the course's motif.
course <- report("data/STREME_Results.html")
theirs <- Filter(function(m) m$id == "37-AGACAGATGG", course$motifs)[[1]]
cat(sprintf("the course: %d motifs, %s E-value %s, longest region %d\n", length(course$motifs), theirs$id, theirs$test_evalue, course$train_positives$maxlen))
out <- file("course.meme", "wb")
writeLines(c("MEME version 5", "", "ALPHABET= ACGT", "", paste("MOTIF", theirs$id), "letter-probability matrix: alength= 4 w= 10 nsites= 772",
  apply(t(pwm(theirs)), 1, function(r) paste(sprintf("%.6f", r), collapse = " "))), out, sep = "\n")
close(out)
fit <- tomtom("course.meme", "tomtom_course")
cat(sprintf("it is like %s\n", paste0(protein(fit$Target_ID[1:8]), " (", signif(fit$E.value[1:8], 2), ")", collapse = ", ")))
save(stack(pwm(theirs), paste("The course:", theirs$id), hits(fit)), "course.svg", 700, 760)

# Save the results.
save_csv <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)
save_csv(with(non_promoter_df, data.frame(region = paste0(seqnames, ":", start, "-", end), chrom = seqnames, start, end)), "regions.csv")
save_csv(with(fit, data.frame(name = Target_ID, p_value = p.value, e_value = E.value, offset = Optimal_offset, overlap = Overlap, strand = Orientation)), "course.csv")
save_csv(words, "words.csv")
save_csv(factors, "factors.csv")
cat(sprintf("saved regions.csv (%d regions), course.csv (%d known motifs), words.csv and factors.csv\n", nrow(non_promoter_df), nrow(fit)))
