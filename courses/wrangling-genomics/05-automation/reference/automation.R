# Automation without BioLang: the course's two scripts as R functions, FastQC run on the computer
# and bwa, samtools and bcftools in their BioContainers images, run on every sample.
suppressPackageStartupMessages(library(VariantAnnotation))

# Write the quality control script.
# read_qc runs FastQC on every FASTQ file of a folder, saves the reports and puts their summaries
# into one file, with a message at each stage, as the course's read_qc.sh does.
read_qc <- function(folder, out, docs) {
  cat("Running FastQC ...\n")
  files <- sort(Sys.glob(file.path(folder, "*.fastq*")))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  status <- system2(Sys.getenv("FASTQC", "fastqc"), c("--quiet", "--outdir", out, files), stdout = FALSE)
  if (status != 0) stop("FastQC failed")
  cat("Saving FastQC results...\n")
  for (zip in Sys.glob(file.path(out, "*.zip"))) unzip(zip, exdir = out)
  cat("Saving summary...\n")
  dir.create(docs, showWarnings = FALSE)
  summaries <- unlist(lapply(sort(Sys.glob(file.path(out, "*", "summary.txt"))), readLines))
  writeLines(summaries, file.path(docs, "fastqc_summaries.txt"))
  invisible(summaries)
}

# Run the quality control script.
read_qc("data", "results/fastqc_untrimmed_reads", "docs")
summary <- readLines("docs/fastqc_summaries.txt")
cat(sprintf("%d lines in docs/fastqc_summaries.txt\n", length(summary)))
writeLines(head(summary, 3))
statuses <- read.delim("docs/fastqc_summaries.txt", header = FALSE, col.names = c("status", "module", "file"))
statuses$file <- sub("\\.fastq\\.gz$", "", statuses$file)
for (s in c("PASS", "WARN", "FAIL")) cat(sprintf("%s %d\n", s, sum(statuses$status == s)))

# Get the genome and the small trimmed reads.
# As in the last lesson: the genome unpacked into data/ref_genome, the reads into
# data/trimmed_fastq_small.
dir.create("data/ref_genome", recursive = TRUE, showWarnings = FALSE)
writeLines(readLines(gzfile("data/ecoli_rel606.fasta.gz")), "data/ref_genome/ecoli_rel606.fasta")
untar("data/sub.tar.gz", exdir = "data")
invisible(file.rename("data/sub", "data/trimmed_fastq_small"))
writeLines(sort(list.files("data/trimmed_fastq_small")))

# Find the tools.
# Each tool in its BioContainers image, at the course's versions; vcfutils.pl comes with bcftools
# and runs in a Perl image.
runtime <- Find(function(r) nzchar(Sys.which(r)) && system2(r, "version", stdout = FALSE, stderr = FALSE) == 0, c("docker", "podman"))
if (is.null(runtime)) stop("No container runtime found: install Docker or Podman, and start it.")
pinned <- c(bwa = "0.7.17--he4a0461_11", samtools = "1.9--h10a08f8_12", bcftools = "1.8--h4da6232_3", perl = "5.32")
image <- sprintf("quay.io/biocontainers/%s:%s", names(pinned), pinned)
names(image) <- names(pinned)
for (i in image) system2(runtime, c("pull", "-q", i), stdout = FALSE)
run <- function(tool, command) {
  out <- tempfile(); err <- tempfile()
  status <- system2(runtime, c("run", "--rm", "-v", shQuote(paste0(normalizePath("."), ":/data")), "-w", "/data",
                               image[[tool]], "sh", "-c", shQuote(command)), stdout = out, stderr = err)
  if (status != 0) stop(sprintf("%s failed: %s", tool, paste(readLines(err), collapse = "\n")))
  invisible(list(stdout = readLines(out), stderr = readLines(err)))
}
dir.create("results", showWarnings = FALSE)
run("bcftools", "cp /usr/local/bin/vcfutils.pl results/vcfutils.pl")
cat(image, sep = "\n")

# Write the variant calling script.
# call_variants is the body of the course's loop: from the first file of a pair, the sample's
# name, the names of its files, and the seven commands of the last lesson.
genome <- "data/ref_genome/ecoli_rel606.fasta"
call_variants <- function(fq1) {
  cat(sprintf("working with file %s\n", fq1))
  base <- sub("_1\\.trim\\.sub\\.fastq$", "", basename(fq1))
  cat(sprintf("base name is %s\n", base))
  fq1 <- sprintf("data/trimmed_fastq_small/%s_1.trim.sub.fastq", base)
  fq2 <- sprintf("data/trimmed_fastq_small/%s_2.trim.sub.fastq", base)
  sam <- sprintf("results/sam/%s.aligned.sam", base)
  bam <- sprintf("results/bam/%s.aligned.bam", base)
  sorted_bam <- sprintf("results/bam/%s.aligned.sorted.bam", base)
  raw_bcf <- sprintf("results/bcf/%s_raw.bcf", base)
  variants <- sprintf("results/vcf/%s_variants.vcf", base)
  final_variants <- sprintf("results/vcf/%s_final_variants.vcf", base)
  run("bwa", sprintf("bwa mem %s %s %s > %s", genome, fq1, fq2, sam))
  run("samtools", sprintf("samtools view -S -b %s > %s", sam, bam))
  run("samtools", sprintf("samtools sort -o %s %s", sorted_bam, bam))
  run("samtools", sprintf("samtools index %s", sorted_bam))
  run("bcftools", sprintf("bcftools mpileup -O b -o %s -f %s %s", raw_bcf, genome, sorted_bam))
  run("bcftools", sprintf("bcftools call --ploidy 1 -m -v -o %s %s", variants, raw_bcf))
  run("perl", sprintf("perl results/vcfutils.pl varFilter %s > %s", variants, final_variants))
  list(base = base, variants = variants, final_variants = final_variants)
}

# Run the variant calling script.
# The genome is indexed once, then each sample goes through the same steps.
run("bwa", sprintf("bwa index %s", genome))
for (d in c("sam", "bam", "bcf", "vcf")) dir.create(file.path("results", d), showWarnings = FALSE)
samples <- sort(list.files("data/trimmed_fastq_small", pattern = "_1\\.trim\\.sub\\.fastq$"))
called <- lapply(file.path("data/trimmed_fastq_small", samples), call_variants)

# Count the variants of each sample.
# The course's answer counts the lines of each filtered VCF file that are not headers; R reads the
# files too, and the metadata gives each clone's generation.
records <- function(path) sum(!startsWith(readLines(path), "#"))
for (c in called) {
  cat(c$final_variants, "\n", sep = "")
  cat(records(c$final_variants), "\n", sep = "")
}
metadata <- read.csv("data/Ecoli_metadata_composite.csv")
counts <- do.call(rbind, lapply(called, function(c) {
  m <- metadata[metadata$run == c$base, ]
  final <- readVcf(c$final_variants)
  snps <- sum(isSNV(final))
  data.frame(run = c$base, strain = m$strain, generation = m$generation, mutator = m$mutator,
             called = records(c$variants), filtered = length(final), snps = snps, indels = length(final) - snps)
}))
counts <- counts[order(counts$generation), ]
for (i in seq_len(nrow(counts))) with(counts[i, ], cat(sprintf("%s generation %d (%s, mutator %s): %d called, %d after filtering, %d SNPs and %d indels\n",
  run, generation, strain, mutator, called, filtered, snps, indels)))

# Save the results.
wide <- data.frame(module = unique(statuses$module))
for (f in unique(statuses$file)) wide[[f]] <- with(statuses[statuses$file == f, ], status[match(wide$module, module)])
write.csv(wide, "summaries.csv", row.names = FALSE)
write.csv(counts, "variant_counts.csv", row.names = FALSE)
