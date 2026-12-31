# Merging, gaps and coverage: which parts of the genome do the exons cover, and how deep?
suppressPackageStartupMessages(library(GenomicRanges))
read_bed <- function(file) {
  x <- read.table(file, sep = "\t", quote = "", comment.char = "")
  # BED counts the start from 0, GRanges from 1.
  GRanges(x[[1]], IRanges(x[[2]] + 1, x[[3]]), name = x[[4]], seqinfo = genome)
}
sizes <- read.table("data/genome.txt")
genome <- Seqinfo(sizes[[1]], sizes[[2]])
answers <- data.frame()
answer <- function(question, x) answers <<- rbind(answers, data.frame(question = question, lines = length(x), bases = sum(as.numeric(width(x)))))

# Which stretches do the exons cover?
exons <- read_bed("data/exons.bed")
merged <- reduce(exons)
print(head(merged, 5))
answer("merged", merged)

# How many exons went into each stretch?
merged$exons <- countOverlaps(merged, exons)
print(head(merged, 5))
answer("several_exons", merged[merged$exons > 1])

# What if stretches close together count as one?
# min.gapwidth is the smallest gap that is kept.
near <- reduce(exons, min.gapwidth = 1001)
near$exons <- countOverlaps(near, exons)
print(head(near, 5))
answer("within_1000", near)

# Which exons were merged?
close <- reduce(exons, min.gapwidth = 91)
found <- findOverlaps(close[1:3], exons)
print(data.frame(close[queryHits(found)], exon = exons$name[subjectHits(found)])[, c("seqnames", "start", "end", "exon")])
answer("within_90", close)

# Which parts of the genome hold no exon?
none <- gaps(merged)
none <- none[strand(none) == "*"]
print(head(none, 5))
answer("no_exon", none)

# How much of the genome is covered once, twice or more?
depth <- GRanges(coverage(exons))
depth <- depth[depth$score > 0]
for (d in 1:5) {
  bases <- sum(width(depth)[depth$score == d])
  cat(d, bases, bases / sum(as.numeric(sizes[[2]])), "\n")
  answer(paste0("depth_", d), depth[depth$score == d])
}

# Where is the genome covered, and how deep?
print(head(depth, 5))
answer("covered", depth)

# Which CpG islands lie where at least ten exons do?
busy <- reduce(depth[depth$score >= 10])
islands <- read_bed("data/cpg.bed")
there <- subsetByOverlaps(islands, busy)
print(head(there, 5))
answer("busy_islands", there)
write.csv(answers, "stretches.csv", row.names = FALSE, quote = FALSE)
print(answers)
