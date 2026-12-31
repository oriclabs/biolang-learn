# Which intervals lie on each other? CpG islands, exons, GWAS SNPs and chromatin states.
suppressPackageStartupMessages(library(GenomicRanges))
read_bed <- function(file) {
  x <- read.table(file, sep = "\t", quote = "", comment.char = "")
  # BED counts the start from 0, GRanges from 1.
  GRanges(x[[1]], IRanges(x[[2]] + 1, x[[3]]), name = x[[4]])
}
answers <- data.frame()
answer <- function(question, x) answers <<- rbind(answers, data.frame(question = question, lines = length(x), bases = sum(as.numeric(width(x)))))

# Which parts of the CpG islands lie in exons?
islands <- read_bed("data/cpg.bed")
exons <- read_bed("data/exons.bed")
pairs <- findOverlaps(islands, exons)
parts <- pintersect(islands[queryHits(pairs)], exons[subjectHits(pairs)])
print(head(parts, 5))
answer("parts", parts)

# Which exon does each island meet?
print(head(data.frame(island = islands$name[queryHits(pairs)], exon = exons$name[subjectHits(pairs)]), 5))

# How many bases do they share?
print(head(data.frame(island = islands$name[queryHits(pairs)], exon = exons$name[subjectHits(pairs)], bases = width(parts)), 10))

# How many exons does each island meet?
islands$exons <- countOverlaps(islands, exons)
print(head(islands, 10))
answer("with_exon", islands[islands$exons > 0])

# Which islands meet no exon?
none <- subsetByOverlaps(islands, exons, invert = TRUE)
print(head(none, 10))
answer("without_exon", none)

# Which exons cover at least half of an island?
half <- width(parts) >= 0.5 * width(islands)[queryHits(pairs)]
print(head(data.frame(island = islands$name[queryHits(pairs)], exon = exons$name[subjectHits(pairs)], bases = width(parts))[half, ], 10))
answer("half", parts[half])

# What changes when the files are sorted?
snps <- read_bed("data/gwas.bed")
states <- read_bed("data/hesc.chromHmm.bed")
found <- findOverlaps(snps, states)
marked <- pintersect(snps[queryHits(found)], states[subjectHits(found)])
cat("SNPs in a chromatin state:", length(marked), "\n")
answer("snps_in_states", marked)

# What do several files say at once?
for (one in list(list("cpg", islands), list("gwas", snps), list("chromhmm", states))) {
  found <- findOverlaps(exons, one[[2]])
  cat(one[[1]], length(found), "\n")
  answer(paste0("exons_", one[[1]]), pintersect(exons[queryHits(found)], one[[2]][subjectHits(found)]))
}
write.csv(answers, "overlaps.csv", row.names = FALSE, quote = FALSE)
print(answers)
