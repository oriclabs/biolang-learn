# Quality control with FastQC and fastqcr: the course's own tool on the reads of the three
# clones, its reports read back in R.
library(fastqcr)
options(readr.show_col_types = FALSE)

# Look at the first read.
first_read <- readLines(gzfile("data/SRR2584863_1.fastq.gz"), n = 4)

writeLines(first_read)

# Decode its quality scores.
# Each character is a score: its code minus 33 (Sanger and Illumina 1.8 onwards).
scores <- utf8ToInt(first_read[4]) - 33
decoded <- data.frame(position = seq_along(scores), base = strsplit(first_read[2], "")[[1]],
  symbol = strsplit(first_read[4], "")[[1]], score = scores, error = 10^(-scores / 10))

cat(sprintf("scores %d to %d, mean %.1f\n", min(scores), max(scores), mean(scores)))
cat(sprintf("score 2 (#) at %d bases, below 20 at %d\n", sum(scores == 2), sum(scores < 20)))

# Run FastQC on every file.
# As the course does: fastqc *.fastq*, its reports moved to results/ and unzipped. --svg
# keeps its pictures as SVG too.
files <- sort(Sys.glob("data/*.fastq.gz"))
out <- "results/fastqc_untrimmed_reads"
dir.create(out, recursive = TRUE)
status <- system2(Sys.getenv("FASTQC", "fastqc"), c("--svg", "--quiet", "--outdir", out, files), stdout = FALSE)
stopifnot(status == 0)
for (zip in Sys.glob(file.path(out, "*.zip"))) unzip(zip, exdir = out)

names <- sub("\\.fastq\\.gz$", "", basename(files))
reports <- lapply(file.path(out, paste0(names, "_fastqc")), function(d) suppressMessages(qc_read(d, verbose = FALSE)))
measure <- function(r, m) r$basic_statistics$Value[r$basic_statistics$Measure == m]

for (r in reports) cat(sprintf("%s reads %s length %s GC %s%% %s\n", measure(r, "Filename"),
  measure(r, "Total Sequences"), measure(r, "Sequence length"), measure(r, "%GC"), measure(r, "Encoding")))

# Look at the quality at each position.
# FastQC drew them: Images/per_base_quality.svg in each report's folder.
images <- file.path(out, paste0(names, "_fastqc"), "Images", "per_base_quality.svg")
stopifnot(all(file.exists(images)))

per_base <- do.call(rbind, lapply(reports, function(r) {
  q <- as.data.frame(r$per_base_sequence_quality)
  data.frame(file = measure(r, "Filename"), position = paste(sub("\\.fastq\\.gz$", "", measure(r, "Filename")), q$Base),
    base = q$Base, mean = q$Mean, median = q$Median,
    lower_quartile = q$`Lower Quartile`, upper_quartile = q$`Upper Quartile`,
    p10 = q$`10th Percentile`, p90 = q$`90th Percentile`)
}))

for (f in unique(per_base$file)) {
  q <- per_base[per_base$file == f, ]
  worst <- q[which.min(q$lower_quartile), ]
  cat(sprintf("%s lowest median %.1f, lowest lower quartile %.1f at %s\n", f, min(q$median), worst$lower_quartile, worst$base))
}

# Decode the other FastQC outputs.
one <- reports[[which(names == "SRR2584863_1")]]

cat(sprintf("deduplicated %.2f%%, overrepresented %d\n", one$total_deduplicated_percentage,
  NROW(one$overrepresented_sequences)))

# Read the summary of one file.
writeLines(readLines(file.path(out, "SRR2584863_1_fastqc", "summary.txt")))

# Put the summaries together.
summaries <- unlist(lapply(Sys.glob(file.path(out, "*", "summary.txt")), readLines))
dir.create("docs")
writeLines(summaries, "docs/fastqc_summaries.txt")

statuses <- do.call(rbind, lapply(reports, function(r) as.data.frame(r$summary)))
statuses$file <- sub("\\.fastq\\.gz$", "", statuses$sample)
for (s in c("PASS", "WARN", "FAIL")) cat(sprintf("%s %d\n", s, sum(statuses$status == s)))

# Save the results.
write.csv(decoded, "first_read.csv", row.names = FALSE)
write.csv(data.frame(file = sapply(reports, measure, "Filename"), encoding = sapply(reports, measure, "Encoding"),
  reads = as.integer(sapply(reports, measure, "Total Sequences")), length = as.integer(sapply(reports, measure, "Sequence length")),
  gc = as.integer(sapply(reports, measure, "%GC"))), "statistics.csv", row.names = FALSE)
write.csv(per_base[, c("position", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90")],
  "per_base_quality.csv", row.names = FALSE)
summaries_table <- data.frame(module = unique(statuses$module))
for (n in names) summaries_table[[n]] <- statuses$status[statuses$file == n][match(summaries_table$module, statuses$module[statuses$file == n])]
write.csv(summaries_table, "summaries.csv", row.names = FALSE)
