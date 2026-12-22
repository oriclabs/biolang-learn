# The lesson in R with dplyr and ggplot2, written by us. FastQC runs in its container, so Docker or
# Podman must be running. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

# Unpack the reads.
unzip("data/unix_lesson.zip", exdir = "data")
folder <- "data/unix_lesson"
samples <- c("Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3")
reads_of <- function(sample) paste0(folder, "/raw_fastq/", sample, ".subset.fq")

# Look at one read.
read <- readLines(reads_of("Mov10_oe_1"), n = 4)
writeLines(read[c(1, 2, 4)])
scores <- utf8ToInt(read[4]) - 33
cat(sprintf("%d bases, scores %d to %d\n", length(scores), min(scores), max(scores)))

# Run FastQC on every sample.
fastqc <- "quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
dir.create("results/fastqc", recursive = TRUE)
runtime <- Sys.getenv("CONTAINER", "docker")
status <- system2(runtime, c("run", "--rm", "-v", shQuote(paste0(getwd(), ":/work")), "-w", "/work", fastqc, "fastqc", "-t", "3", "--extract", "--delete", "-o", "results/fastqc", reads_of(samples)), stdout = FALSE, stderr = FALSE)
stopifnot(status == 0)
report <- function(sample, file) strsplit(readLines(paste0("results/fastqc/", sample, ".subset_fastqc/", file)), "\t")
reports <- lapply(setNames(samples, samples), report, "fastqc_data.txt")
# The rows of one module, without its title and the names of its columns.
module <- function(lines, title) {
  first <- sapply(lines, `[`, 1)
  start <- which(first == paste0(">>", title))
  end <- which(first == ">>END_MODULE" & seq_along(first) > start)[1]
  Filter(\(l) !startsWith(l[1], "#"), lines[seq_len(end - start - 1) + start])
}
part <- function(rows, i) sapply(rows, `[`, i)
statistics <- bind_rows(lapply(samples, function(s) {
  rows <- module(reports[[s]], "Basic Statistics")
  basic <- setNames(part(rows, 2), part(rows, 1))
  unique_part <- as.numeric(Filter(\(l) l[1] == "#Total Deduplicated Percentage", reports[[s]])[[1]][2])
  data.frame(sample = s, reads = as.integer(basic[["Total Sequences"]]), length = as.integer(basic[["Sequence length"]]), gc = as.integer(basic[["%GC"]]), duplicates = round(100 - unique_part, 1))
}))
with(statistics, cat(sprintf("%s: %d reads of %d bases, GC %d%%, %.1f%% duplicates\n", sample, reads, length, gc, duplicates), sep = ""))

# Put the verdicts side by side.
summary <- bind_cols(module = part(report(samples[1], "summary.txt"), 2), lapply(setNames(samples, samples), \(s) part(report(s, "summary.txt"), 1)))
cat(paste0(summary$module, ": ", do.call(paste, summary[samples]), "\n"), sep = "")

# Follow the quality along the read.
middle <- function(label) sapply(strsplit(label, "-"), \(v) mean(as.integer(v)))
quality <- bind_rows(lapply(samples, function(s) {
  q <- module(reports[[s]], "Per base sequence quality")
  data.frame(place = paste(s, part(q, 1)), sample = s, position = middle(part(q, 1)), mean = round(as.numeric(part(q, 2)), 3), lower_quartile = as.numeric(part(q, 4)))
}))
curves <- function(t, x, y, by, title, xlabel, ylabel, file) {
  picture <- ggplot(t, aes({{ x }}, {{ y }}, colour = {{ by }})) + geom_line() + geom_point(size = 1) + labs(title = title, x = xlabel, y = ylabel)
  ggsave(file, picture, width = 8, height = 5, device = grDevices::svg)
}
curves(quality, position, mean, sample, "Quality along the read", "Position in the read", "Mean quality", "quality.svg")
worst <- quality |> slice_min(lower_quartile, n = 1, with_ties = FALSE, by = sample)
with(worst, cat(sprintf("%s: lowest lower quartile %.0f at position %.0f\n", sample, lower_quartile, position), sep = ""))

# See the first bases, which are never random.
rows <- module(reports$Mov10_oe_1, "Per base sequence content")
content <- bind_rows(lapply(rows, \(l) data.frame(place = paste(l[1], c("G", "A", "T", "C")), position = middle(l[1]), base = c("G", "A", "T", "C"), percent = round(as.numeric(l[2:5]), 3))))
curves(content, position, percent, base, "Bases along the read, Mov10_oe_1", "Position in the read", "Percent of reads", "bases.svg")
spread <- content |> summarise(spread = max(percent) - min(percent), .by = position)
cat(sprintf("most and least common base differ by up to %.1f points in the first 12 positions, %.1f later\n", max(spread$spread[spread$position <= 12]), max(spread$spread[spread$position > 12 & spread$position < 95])))

# Compare the GC of the reads.
gc <- bind_rows(lapply(samples, function(s) {
  g <- module(reports[[s]], "Per sequence GC content")
  count <- as.numeric(part(g, 2))
  data.frame(place = paste(s, part(g, 1)), sample = s, gc = as.integer(part(g, 1)), percent = round(count / sum(count) * 100, 3))
}))
curves(gc, gc, percent, sample, "GC content of the reads", "GC of a read, %", "Percent of reads", "gc.svg")
peak <- gc |> slice_max(percent, n = 1, with_ties = FALSE, by = sample)
with(peak, cat(sprintf("%s: highest at GC %d%%, %.1f%% of the reads\n", sample, gc, percent), sep = ""))

# Ask where the repeated sequences come from.
# MOV10 as it leaves the cell: its exons, cut from chromosome 1 and joined.
gtf <- grep('transcript_id "NM_001130079"', readLines(paste0(folder, "/reference_data/chr1-hg19_genes.gtf")), value = TRUE, fixed = TRUE) |> strsplit("\t")
exons <- data.frame(type = part(gtf, 3), start = as.integer(part(gtf, 4)), end = as.integer(part(gtf, 5))) |> filter(type == "exon") |> arrange(start)
chr1 <- paste(readLines(paste0(folder, "/reference_data/chr1.fa"))[-1], collapse = "")
mov10 <- toupper(paste(substring(chr1, exons$start, exons$end), collapse = ""))
cat("MOV10: ", nrow(exons), " exons, ", nchar(mov10), " bases\n", sep = "")
mouse <- paste(readLines("data/mouse_mov10.fa")[-1], collapse = "")
cat("mouse Mov10: ", nchar(mouse), " bases\n", sep = "")
# The kit keeps the strand, and these reads run against the gene: turn each around first.
turn <- function(seq) sapply(strsplit(chartr("ACGT", "TGCA", seq), ""), \(b) paste(rev(b), collapse = ""))
repeated <- bind_rows(lapply(samples, function(s) {
  found <- module(reports[[s]], "Overrepresented sequences")
  seq <- turn(part(found, 1))
  from_mouse <- sapply(seq, grepl, x = mouse, fixed = TRUE)
  data.frame(sample = s, sequences = length(seq), human = sum(sapply(seq, grepl, x = mov10, fixed = TRUE)), mouse = sum(from_mouse), percent = round(sum(as.numeric(part(found, 3))[from_mouse]), 2))
}))
with(repeated, cat(sprintf("%s: %d sequences, %d in human MOV10, %d in mouse Mov10 (%.2f%% of the reads)\n", sample, sequences, human, mouse, percent), sep = ""))

save_table <- function(t, file) write.csv(t, file, row.names = FALSE, na = "")
save_table(statistics, "statistics.csv")
save_table(summary, "verdicts.csv")
save_table(quality, "quality.csv")
save_table(content, "bases.csv")
save_table(gc, "gc.csv")
save_table(repeated, "repeated.csv")
