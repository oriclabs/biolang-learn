# BioContainers without BioLang: Docker run from R, Quay asked with jsonlite, and Bioconductor's Biostrings and
# Rsamtools reading the same files to check what seqkit and samtools say.
suppressPackageStartupMessages({
  library(Biostrings)
  library(Rsamtools)
  library(jsonlite)
})

# Step 1: find a container runtime
runtime <- Find(function(r) nzchar(Sys.which(r)) && system2(r, "version", stdout = FALSE, stderr = FALSE) == 0, c("docker", "podman"))
if (is.null(runtime)) stop("No container runtime found: install Docker or Podman, and start it.")
cat(sprintf("runtime: %s\n", runtime))

# Step 2: find the tools, and the versions this tutorial uses
pinned <- c(seqkit = "2.14.0--hb192632_0", samtools = "1.25--h9dcdb79_0")
for (name in names(pinned)) {
  info <- fromJSON(sprintf("https://quay.io/api/v1/repository/biocontainers/%s?includeTags=true", name))
  # The description is Markdown; its line starting "> " says what the tool does.
  what <- grep("^> ", strsplit(info$description, "\n")[[1]], value = TRUE)[1]
  cat(sprintf("%s: %s\n", info$name, substring(what, 3)))
  cat(sprintf("  version %s: %s\n", pinned[[name]], if (pinned[[name]] %in% names(info$tags)) "listed" else "missing"))
}

# Step 3: pull the images
pull <- function(name) {
  image <- sprintf("quay.io/biocontainers/%s:%s", name, pinned[[name]])
  system2(runtime, c("pull", image))
  image
}
seqkit <- pull("seqkit")
samtools <- pull("samtools")
cat(seqkit, "\n", samtools, "\n", sep = "")

# The folder is mounted at /data in the container, as BioLang does.
container_run <- function(image, command) {
  system2(runtime, c("run", "--rm", "-v", shQuote(paste0(normalizePath("."), ":/data")), "-w", "/data", image, "sh", "-c", shQuote(command)), stdout = TRUE)
}

# Step 4: run seqkit on the reads
stats <- read.delim(text = container_run(seqkit, "seqkit stats -T -a data/test_1.fastq.gz"), check.names = FALSE)
cat(sprintf("seqkit: %d reads, %d bases, lengths %d to %d, GC %s%%\n", stats$num_seqs, stats$sum_len, stats$min_len, stats$max_len, format(stats[["GC(%)"]])))

# Step 5: check it against Biostrings
reads <- readDNAStringSet("data/test_1.fastq.gz", format = "fastq")
gc <- round(100 * sum(letterFrequency(reads, "GC")) / sum(width(reads)), 2)
cat(sprintf("read directly: %d reads, %d bases, lengths %d to %d, GC %s%%\n", length(reads), sum(width(reads)), min(width(reads)), max(width(reads)), format(gc)))
same <- stats$num_seqs == length(reads) && stats$sum_len == sum(width(reads)) && stats$min_len == min(width(reads)) &&
  stats$max_len == max(width(reads)) && stats[["GC(%)"]] == gc
cat(sprintf("the same: %s\n", tolower(same)))

# Step 6: run samtools on the alignments, and check it with Rsamtools
flags <- container_run(samtools, "samtools flagstat data/test.paired_end.sorted.bam")
count <- function(what) as.integer(strsplit(grep(what, flags, fixed = TRUE, value = TRUE)[1], " ")[[1]][1])
bam <- "data/test.paired_end.sorted.bam"
counted <- function(...) countBam(bam, param = ScanBamParam(flag = scanBamFlag(...)))$records
ours <- c(total = counted(), mapped = counted(isUnmappedQuery = FALSE), proper = counted(isProperPair = TRUE))
cat(sprintf("samtools: %d reads, %d mapped, %d properly paired\n", count(" in total"), count(" mapped ("), count(" properly paired")))
cat(sprintf("read directly: %d reads, %d mapped, %d properly paired\n", ours[["total"]], ours[["mapped"]], ours[["proper"]]))
cat(sprintf("the same: %s\n", tolower(all(c(count(" in total"), count(" mapped ("), count(" properly paired")) == ours))))

# Step 7: save what the tools found
found <- data.frame(tool = c("seqkit", "seqkit", "samtools", "samtools", "samtools"),
  measure = c("reads", "bases", "reads", "mapped", "properly paired"),
  value = c(stats$num_seqs, stats$sum_len, count(" in total"), count(" mapped ("), count(" properly paired")))
write.csv(found, "out/bioconductor-tools.csv", row.names = FALSE, quote = FALSE)
cat(sprintf("saved %d rows\n", nrow(read.csv("out/bioconductor-tools.csv"))))
