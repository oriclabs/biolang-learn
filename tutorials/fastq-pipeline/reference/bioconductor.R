# The FASTQ quality control tutorial with Bioconductor: the expected output.
# https://biolang.dev/docs/tutorials/fastq-pipeline.html
suppressPackageStartupMessages(library(Biostrings))

scores_of <- function(reads) as(quality(reads), "IntegerList")

# ShortRead's trimmers use another rule, so it is written out here. This keeps
# a read up to the last place where 5 bases in a row have a mean quality of at
# least the threshold.
trim_end <- function(scores, threshold) {
  if (length(scores) < 5) return(0)
  for (end in length(scores):5) if (mean(scores[(end - 4):end]) >= threshold) return(end)
  0
}

# Step 1: read the file
reads <- readQualityScaledDNAStringSet("data/reads.fastq")
names(reads) <- sub(" .*", "", names(reads))
cat(sprintf("reads %d\n", length(reads)))
cat(sprintf("first %s length %d\n", names(reads)[1], width(reads)[1]))
cat(sprintf("starts %s\n", subseq(reads[[1]], 1, 20)))

# Step 2: the quality letters are scores
scores <- scores_of(reads)
cat(sprintf("letters %s\n", substr(as.character(quality(reads))[1], 1, 10)))
cat(sprintf("scores %s\n", paste(scores[[1]][1:10], collapse = " ")))

# Step 3: what a score means
for (q in c(10, 20, 30)) cat(sprintf("Q%d chance of error %.4f\n", q, 10^(-q / 10)))

# Step 4: the mean quality of each read
means <- mean(scores)
cat(sprintf("%s mean quality %.2f\n", names(reads)[1:5], means[1:5]), sep = "")

# Step 5: how many reads are good
cat(sprintf("below 20: %d\n", sum(means < 20)))
cat(sprintf("20 to 30: %d\n", sum(means >= 20 & means < 30)))
cat(sprintf("30 or more: %d\n", sum(means >= 30)))

# Step 6: trim the bad end of each read
left <- sapply(as.list(scores), trim_end, 20)
trimmed <- subseq(reads, 1, left)
cat(sprintf("read005 %d bases, %d after trimming\n", width(reads)[5], width(trimmed)[5]))
cat(sprintf("reads trimmed %d\n", sum(width(trimmed) < width(reads))))
cat(sprintf("bases removed %d\n", sum(width(reads) - width(trimmed))))

# Step 7: keep the reads that are long and good enough
kept <- trimmed[width(trimmed) >= 50]
kept <- kept[mean(scores_of(kept)) >= 25]
cat(sprintf("kept %d of %d\n", length(kept), length(reads)))

# Step 8: before and after
report <- function(name, r) {
  cat(sprintf("%s reads %d bases %d mean quality %.2f\n", name, length(r), sum(width(r)), mean(unlist(scores_of(r)))))
}
report("before", reads)
report("after", kept)
cat(sprintf("GC content %.2f%%\n", mean(letterFrequency(kept, "GC", as.prob = TRUE)) * 100))

# Step 9: save the clean reads
writeQualityScaledXStringSet(kept, "out/bioconductor-clean.fastq")
cat(sprintf("saved %d reads\n", length(readQualityScaledDNAStringSet("out/bioconductor-clean.fastq"))))
