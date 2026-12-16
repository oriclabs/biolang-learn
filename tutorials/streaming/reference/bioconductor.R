# The Streaming tutorial with Bioconductor: the expected output.
# https://biolang.dev/docs/tutorials/streaming.html
suppressPackageStartupMessages(library(ShortRead))

path <- "data/many_reads.fastq"

# Calls `use` with the file's reads, n at a time, until it returns FALSE.
in_batches <- function(file, n, use) {
  streamer <- FastqStreamer(file, n = n)
  on.exit(close(streamer))
  while (length(batch <- yield(streamer))) if (isFALSE(use(batch))) break
}
mean_quality <- function(batch) alphabetScore(quality(batch)) / width(batch)
gc <- function(batch) as.vector(letterFrequency(sread(batch), "GC")) / width(batch)

# Step 1: open the file and take a few reads
con <- file(path, "r")
read_ids <- function(n) sub("^@", "", readLines(con, n = 4 * n)[seq(1, 4 * n, by = 4)])
cat(sprintf("first %s\n", paste(read_ids(3), collapse = ", ")))
cat(sprintf("next %s\n", read_ids(1)))
close(con)

# Step 2: go through the whole file in batches
batches <- reads <- bases <- 0
in_batches(path, 2000, function(batch) {
  batches <<- batches + 1
  reads <<- reads + length(batch)
  bases <<- bases + sum(width(batch))
})
cat(sprintf("batches %d\n", batches))
cat(sprintf("reads %d bases %d\n", reads, bases))

# Step 3: does anything change along the file?
number <- 0
in_batches(path, 2000, function(batch) {
  number <<- number + 1
  cat(sprintf("batch %d mean quality %.2f GC %.1f%%\n", number, mean(mean_quality(batch)), mean(gc(batch)) * 100))
})

# Step 4: stop as soon as you have the answer
in_batches(path, 1000, function(batch) {
  rich <- which(gc(batch) >= 0.7)
  if (length(rich) == 0) return(TRUE)
  cat(sprintf("first read with 70%% GC %s\n", as.character(id(batch))[rich[1]]))
  FALSE
})

# Step 5: keep the good reads, from file to file
good_file <- "out/bioconductor-good.fastq"
unlink(good_file)
short <- low <- 0
in_batches(path, 2000, function(batch) {
  long <- width(batch) >= 60
  good <- long & mean_quality(batch) >= 25
  short <<- short + sum(!long)
  low <<- low + sum(long & !good)
  writeFastq(batch[good], good_file, mode = "a", compress = FALSE)
})
cat(sprintf("kept %d of %d\n", reads - short - low, reads))
cat(sprintf("too short %d low quality %d\n", short, low))

# Step 6: check the new file
saved <- integer(0)
in_batches(good_file, 2000, function(batch) saved <<- c(saved, width(batch)))
cat(sprintf("reads %d bases %d shortest %d\n", length(saved), sum(saved), min(saved)))
