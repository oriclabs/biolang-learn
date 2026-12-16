# BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
# against BioLang reading the same files, from R. Needs Docker (or Podman, Singularity or Apptainer).
library(biolang)

# Step 1: find a container runtime
runtime <- bl$container_available()
if (is.null(runtime$runtime)) {
  stop("No container runtime found: install Docker, Podman, Singularity or Apptainer, and start it.")
}
cat(sprintf("runtime: %s\n", runtime$runtime))

# Step 2: find the tools, and the versions this tutorial uses
pinned <- c(seqkit = "2.14.0--hb192632_0", samtools = "1.25--h9dcdb79_0")
for (name in names(pinned)) {
  info <- bl$biocontainers_info(name)
  listed <- vapply(bl$biocontainers_versions(name), function(v) v$version, "")
  # The description is Markdown; its line starting "> " says what the tool does.
  lines <- strsplit(info$description, "\n")[[1]]
  what <- lines[startsWith(lines, "> ")][1]
  cat(sprintf("%s: %s\n", info$name, substring(what, 3)))
  cat(sprintf("  version %s: %s\n", pinned[[name]], if (pinned[[name]] %in% listed) "listed" else "missing"))
}

# Step 3: pull the images
seqkit <- bl$tool_pull("seqkit", pinned[["seqkit"]])$image
samtools <- bl$tool_pull("samtools", pinned[["samtools"]])$image
cat(seqkit, samtools, sep = "\n")

# Step 4: run seqkit on the reads
run <- bl$container_run(seqkit, "seqkit stats -T -a data/test_1.fastq.gz")
lines <- strsplit(trimws(run$stdout), "\n")[[1]]
field <- setNames(strsplit(lines[2], "\t")[[1]], strsplit(lines[1], "\t")[[1]])
cat(sprintf("seqkit: %s reads, %s bases, lengths %s to %s, GC %s%%\n",
            field[["num_seqs"]], field[["sum_len"]], field[["min_len"]], field[["max_len"]], field[["GC(%)"]]))

# Step 5: check it against BioLang
stats <- bl$read_stats("data/test_1.fastq.gz")
gc <- round(stats$gc_content * 100, 2)
cat(sprintf("read directly: %d reads, %d bases, lengths %d to %d, GC %s%%\n",
            stats$total_reads, stats$total_bases, stats$length$min, stats$length$max, gc))
same <- as.integer(field[["num_seqs"]]) == stats$total_reads && as.integer(field[["sum_len"]]) == stats$total_bases &&
  as.integer(field[["min_len"]]) == stats$length$min && as.integer(field[["max_len"]]) == stats$length$max &&
  as.numeric(field[["GC(%)"]]) == gc
cat(sprintf("the same: %s\n", tolower(same)))

# Step 6: run samtools on the alignments, and check it too
flags <- strsplit(bl$container_run(samtools, "samtools flagstat data/test.paired_end.sorted.bam")$stdout, "\n")[[1]]
count <- function(what) as.integer(strsplit(flags[grepl(what, flags, fixed = TRUE)][1], " ")[[1]][1])
ours <- bl$flagstat(bl$read_bam("data/test.paired_end.sorted.bam"))
cat(sprintf("samtools: %d reads, %d mapped, %d properly paired\n", count(" in total"), count(" mapped ("), count(" properly paired")))
cat(sprintf("read directly: %d reads, %d mapped, %d properly paired\n", ours$total, ours$mapped, ours$proper_pair))
same <- count(" in total") == ours$total && count(" mapped (") == ours$mapped && count(" properly paired") == ours$proper_pair
cat(sprintf("the same: %s\n", tolower(same)))

# Step 7: save what the tools found
table <- data.frame(
  tool = c("seqkit", "seqkit", "samtools", "samtools", "samtools"),
  measure = c("reads", "bases", "reads", "mapped", "properly paired"),
  value = c(as.integer(field[["num_seqs"]]), as.integer(field[["sum_len"]]),
            count(" in total"), count(" mapped ("), count(" properly paired"))
)
invisible(bl$write_csv(table, "out/r-tools.csv"))
cat(sprintf("saved %d rows\n", nrow(bl$read_csv("out/r-tools.csv"))))
