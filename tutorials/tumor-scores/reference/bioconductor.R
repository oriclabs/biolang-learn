# Two scores of a tumor, with Biostrings and GenomicAlignments: how many of
# its repeats changed, and how many mutations it has.
suppressPackageStartupMessages({
  library(Biostrings)
  library(GenomicAlignments)
})

# The length of each read's letters over a repeat, for the reads that reach 5
# bases past it on both sides.
lengths_over <- function(reads, name, start, end) {
  reads <- reads[seqnames(reads) == name & start(reads) <= start - 5 & end(reads) >= end + 5]
  first <- start - start(reads) + 1
  changes <- vapply(seq_along(reads), function(i) {
    ops <- explodeCigarOps(cigar(reads)[i])[[1]]
    n <- explodeCigarOpLengths(cigar(reads)[i])[[1]]
    sum(n[ops == "I"]) - sum(n[ops == "D"])
  }, 0)
  end - start + 1 + changes
}

score <- function(tumor_bam, normal_bam, sites) {
  tumor <- readGAlignments(tumor_bam)
  normal <- readGAlignments(normal_bam)
  for (i in seq_len(nrow(sites))) {
    s <- sites[i, ]
    a <- lengths_over(tumor, s$chrom, s$start, s$end)
    b <- lengths_over(normal, s$chrom, s$start, s$end)
    counts <- table(rep(c("tumor", "normal"), c(length(a), length(b))), c(a, b))
    sites$tumor[i] <- mean(a)
    sites$normal[i] <- mean(b)
    sites$p[i] <- if (ncol(counts) > 1) suppressWarnings(chisq.test(counts, correct = FALSE)$p.value) else 1
  }
  changed <- p.adjust(sites$p, "BH") < 0.05
  list(sites = sites, unstable = sum(changed), tested = nrow(sites), score = 100 * mean(changed))
}

# Step 1: the repeats of the reference
reference <- readDNAStringSet("data/tumor_reference.fa")
repeats <- "([ACGT])\\1{9,}|([ACGT]{2})\\2{4,}|([ACGT]{3})\\3{4,}|([ACGT]{4})\\4{4,}|([ACGT]{5})\\5{4,}"
sites <- do.call(rbind, lapply(names(reference), function(name) {
  hits <- gregexpr(repeats, as.character(reference[[name]]), perl = TRUE)[[1]]
  if (hits[1] < 0) return(NULL)
  units <- apply(attr(hits, "capture.length"), 1, max)
  starts <- as.integer(hits)
  data.frame(chrom = name, start = starts, end = starts + attr(hits, "match.length") - 1,
             unit = substring(as.character(reference[[name]]), starts, starts + units - 1))
}))
cat(nrow(sites), "repeats\n")

# Step 2: how long their units are
cat(sprintf("unit of %d: %d\n", 1:4, tabulate(nchar(sites$unit), 4)), sep = "")

# Step 3: patient A's tumor beside the same patient's blood
a <- score("data/tumor_a.bam", "data/normal_a.bam", sites)
cat(sprintf("patient A: %d of %d repeats changed, score %.1f\n", a$unstable, a$tested, a$score))

# Step 4: the repeats that became shortest
shortest <- a$sites[order(a$sites$tumor - a$sites$normal), ][1:3, ]
cat(sprintf("%s %s: %.1f to %.1f bases\n", shortest$chrom, shortest$unit, shortest$normal, shortest$tumor), sep = "")

# Step 5: patient B
b <- score("data/tumor_b.bam", "data/normal_b.bam", sites)
cat(sprintf("patient B: %d of %d repeats changed, score %.1f\n", b$unstable, b$tested, b$score))

# Step 6: the mutations found in both tumors
mutations <- read.delim("data/tumor_mutations.maf")
cat(nrow(mutations), "mutations\n")

# Step 7: mutations that change a protein, for each million bases read
bed <- read.delim("data/tumor_panel.bed", header = FALSE)
panel <- reduce(GRanges(bed$V1, IRanges(bed$V2 + 1, bed$V3)))
at <- GRanges(mutations$Chromosome, IRanges(mutations$Start_Position, width = 1))
mutations <- mutations[at %over% panel, ]
changes <- c("Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del")
burden <- function(rows) {
  counts <- table(factor(rows$Tumor_Sample_Barcode, c("A", "B")))
  per_million <- counts / (sum(width(panel)) / 1e6)
  cat(sprintf("%s %d %.1f\n", names(counts), counts, per_million), sep = "")
  invisible(per_million)
}
burden(mutations[mutations$Variant_Classification %in% changes, ])

# Step 8: only those with enough reads to be sure
sure <- mutations[mutations$t_depth >= 25 & mutations$t_alt_count / mutations$t_depth >= 0.05, ]
per_million <- burden(sure[sure$Variant_Classification %in% changes, ])

# Step 9: the silent ones as well, as some laboratories count
burden(sure[sure$Variant_Classification %in% c(changes, "Silent"), ])

# Step 10: both scores together
cat(sprintf("patient %s: repeats %s, mutations %s\n", c("A", "B"),
            ifelse(c(a$score, b$score) >= 10, "unstable", "stable"),
            ifelse(per_million >= 10, "many", "few")), sep = "")
