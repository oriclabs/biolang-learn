# Trimming and filtering with Trimmomatic, then FastQC, read with fastqcr: the course's own
# tools on the reads of the three clones, their reports read back in R.
library(fastqcr)
options(readr.show_col_types = FALSE)

# Look at the Nextera adapters.
# Trimmomatic comes with files of adapter sequences; the course copies the Nextera ones
# next to the reads, where this lesson's download puts them too.
lines <- readLines("data/NexteraPE-PE.fa")
names <- sub("^>", "", lines[c(TRUE, FALSE)])
seqs <- lines[c(FALSE, TRUE)]
cat(sprintf("%s %d %s\n", names, nchar(seqs), seqs), sep = "")

# Trim one pair of files.
# As the course runs it, from the folder of the reads. Trimmomatic writes its report to
# stderr; its last lines give the counts.
trim <- function(base) {
  old <- setwd("data")
  on.exit(setwd(old))
  out <- system2(Sys.getenv("TRIMMOMATIC", "trimmomatic"), c("PE",
    paste0(base, c("_1.fastq.gz", "_2.fastq.gz", "_1.trim.fastq.gz", "_1un.trim.fastq.gz",
      "_2.trim.fastq.gz", "_2un.trim.fastq.gz")),
    "SLIDINGWINDOW:4:20", "MINLEN:25", "ILLUMINACLIP:NexteraPE-PE.fa:2:40:15"), stdout = TRUE, stderr = TRUE)
  stopifnot(is.null(attr(out, "status")))
  grep("^Input Read Pairs:", out, value = TRUE)
}

cat(trim("SRR2589044"), "\n", sep = "")

# Look at the output files.
for (f in sort(Sys.glob("data/SRR2589044*"))) cat(sprintf("%s %.1fM\n", basename(f), file.size(f) / 1048576))

# Trim every pair with a loop.
counts <- NULL
for (infile in sort(Sys.glob("data/*_1.fastq.gz"))) {
  base <- sub("_1\\.fastq\\.gz$", "", basename(infile))
  line <- trim(base)
  cat(base, " ", line, "\n", sep = "")
  n <- as.integer(regmatches(line, gregexpr("(?<=: )\\d+", line, perl = TRUE))[[1]])
  counts <- rbind(counts, data.frame(sample = base, input_pairs = n[1], both_surviving = n[2],
    forward_only = n[3], reverse_only = n[4], dropped = n[5]))
}

# Move the trimmed files.
dir.create("data/trimmed_fastq")
for (f in Sys.glob("data/*.trim*")) file.rename(f, file.path("data/trimmed_fastq", basename(f)))
writeLines(sort(list.files("data/trimmed_fastq")))

# Check the trimmed reads with FastQC.
# The course's bonus exercise: FastQC run again, on every trimmed file, its reports beside
# them. --svg keeps its pictures as SVG too.
out <- "data/trimmed_fastq"
files <- sort(Sys.glob(file.path(out, "*.fastq.gz")))
status <- system2(Sys.getenv("FASTQC", "fastqc"), c("--svg", "--quiet", files), stdout = FALSE)
stopifnot(status == 0)
for (zip in Sys.glob(file.path(out, "*.zip"))) unzip(zip, exdir = out)
names <- sub("\\.fastq\\.gz$", "", basename(files))
reports <- lapply(file.path(out, paste0(names, "_fastqc")), function(d) suppressMessages(qc_read(d, verbose = FALSE)))
measure <- function(r, m) r$basic_statistics$Value[r$basic_statistics$Measure == m]

for (r in reports) cat(sprintf("%s reads %s length %s GC %s%%\n", measure(r, "Filename"),
  measure(r, "Total Sequences"), measure(r, "Sequence length"), measure(r, "%GC")))

# The quality at each position, and for one file the lengths and the adapters left: FastQC
# drew them, in Images/ in each report's folder.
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

statuses <- do.call(rbind, lapply(reports, function(r) as.data.frame(r$summary)))
statuses$file <- sub("\\.fastq\\.gz$", "", statuses$sample)
for (s in c("PASS", "WARN", "FAIL")) cat(sprintf("%s %d\n", s, sum(statuses$status == s)))
adapters <- statuses[statuses$module == "Adapter Content", ]
cat(sprintf("%s adapter content %s\n", adapters$file, adapters$status), sep = "")

# Save the results.
write.csv(counts, "trimming.csv", row.names = FALSE)
write.csv(data.frame(file = sapply(reports, measure, "Filename"),
  reads = as.integer(sapply(reports, measure, "Total Sequences")), length = sapply(reports, measure, "Sequence length"),
  gc = as.integer(sapply(reports, measure, "%GC"))), "statistics.csv", row.names = FALSE)
write.csv(per_base[, c("position", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90")],
  "per_base_quality.csv", row.names = FALSE)
summaries_table <- data.frame(module = unique(statuses$module))
for (n in names) summaries_table[[n]] <- statuses$status[statuses$file == n][match(summaries_table$module, statuses$module[statuses$file == n])]
write.csv(summaries_table, "summaries.csv", row.names = FALSE)
