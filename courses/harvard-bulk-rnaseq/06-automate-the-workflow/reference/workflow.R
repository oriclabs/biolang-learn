# The lesson in base R, written by us. The tools run in their containers, so Docker or Podman must be
# running. Run from the lesson's folder, with data/ beside it.

# Unpack the reads and the genome.
unzip("data/unix_lesson.zip", exdir = "data")
ref <- "data/unix_lesson/reference_data/"
raw <- "data/unix_lesson/raw_fastq/"
for (folder in c("index", "logs", "done", "results/fastqc", "results/STAR", "results/qualimap", "results/salmon")) dir.create(folder, recursive = TRUE)

# Write down the settings once.
genome <- paste0(ref, "chr1.fa")
genes <- paste0(ref, "chr1-hg19_genes.gtf")
at_once <- 2
runtime <- Sys.getenv("CONTAINER", "docker")
tools <- c(fastqc = "fastqc:0.12.1--hdfd78af_0", star = "star:2.7.11b--h5ca1c30_8", qualimap = "qualimap:2.2.2c--hdfd78af_2",
  salmon = "salmon:1.10.3--h45fbf2d_5", gffread = "gffread:0.12.7--h077b44d_6")
cat(paste0(names(tools), " ", sub("--.*", "", sub(".*:", "", tools)), "\n"), sep = "")

# Run a step only when it is not done.
run_step <- function(sample, name, command) {
  mark <- sprintf("done/%s.%s", sample, name)
  if (file.exists(mark)) return("kept")
  log <- sprintf("logs/%s.log", sample)
  cat(format(Sys.time()), tools[[name]], "\n", command, "\n", file = log, append = TRUE)
  output <- suppressWarnings(system2(runtime, c("run", "--rm", "-v", shQuote(paste0(getwd(), ":/work")), "-w", "/work", paste0("quay.io/biocontainers/", tools[[name]]), command), stdout = TRUE, stderr = TRUE))
  code <- if (is.null(attr(output, "status"))) 0 else attr(output, "status")
  cat(output, paste("exit code", code), "", sep = "\n", file = log, append = TRUE)
  if (code != 0) return("failed")
  file.create(mark)
  "made"
}

# Prepare the indexes.
index <- c(star = paste("STAR --runMode genomeGenerate --runThreadN 4 --genomeDir index/star --outTmpDir /tmp/star --genomeFastaFiles", genome, "--sjdbGTFfile", genes, "--sjdbOverhang 99 --genomeSAindexNbases 12 --genomeSAsparseD 4 --limitGenomeGenerateRAM 3000000000 --outFileNamePrefix index/star_"),
  gffread = paste("gffread -w index/transcripts.fa -g", genome, genes),
  salmon = "salmon index -t index/transcripts.fa -i index/salmon -k 31")
for (name in names(index)) cat(sprintf("index, %s: %s\n", name, run_step("index", name, index[[name]])))

# Write the workflow for one sample.
process <- function(fq) {
  sample <- sub(".subset.fq", "", basename(fq), fixed = TRUE)
  steps <- c(fastqc = paste("fastqc -o results/fastqc", fq),
    star = sprintf("STAR --runThreadN 2 --genomeDir index/star --outTmpDir /tmp/star --readFilesIn %s --outFileNamePrefix results/STAR/%s_ --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes Standard --limitBAMsortRAM 1000000000", fq, sample),
    qualimap = sprintf("qualimap rnaseq -outdir results/qualimap/%s -a proportional -bam results/STAR/%s_Aligned.sortedByCoord.out.bam -p strand-specific-reverse -gtf %s --java-mem-size=1500M", sample, sample, genes),
    salmon = sprintf("salmon quant -i index/salmon -l A -r %s -o results/salmon/%s --useVBOpt --validateMappings -p 1", fq, sample))
  state <- c(sample = sample)
  for (name in names(steps)) state[[name]] <- if ("failed" %in% state) "not run" else run_step(sample, name, steps[[name]])
  as.data.frame(as.list(state))
}
tell <- function(rows) with(rows, cat(sprintf("%s: fastqc %s, star %s, qualimap %s, salmon %s\n", sample, fastqc, star, qualimap, salmon), sep = ""))

# Try it on one sample.
reads <- paste0(raw, c("Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3"), ".subset.fq")
tell(process(reads[1]))

# Run it on all samples, two at a time, with a damaged file among them.
damaged <- paste0(raw, "Damaged.subset.fq")
writeBin(readBin(reads[3], "raw", 20050), damaged)
workers <- parallel::makePSOCKcluster(at_once)
parallel::clusterExport(workers, c("run_step", "tools", "runtime", "genes"))
states <- do.call(rbind, parallel::parLapplyLB(workers, c(reads, damaged), process))
parallel::stopCluster(workers)
tell(states)

# See why the file failed.
why <- grep("truncated", readLines("logs/Damaged.log"), value = TRUE)[1]
cat(trimws(sub(".*Exception: ", "", why)), "\n", sep = "")

# Collect the counts of the samples that worked.
good <- with(states, sample[salmon %in% c("made", "kept")])
counted <- lapply(good, function(s) read.delim(sprintf("results/salmon/%s/quant.sf", s)))
counts <- setNames(data.frame(counted[[1]]$Name, lapply(counted, `[[`, "NumReads")), c("transcript", good))
cat(sprintf("%d transcripts in %d samples\n", nrow(counts), length(good)))
cat(sprintf("%s: %.0f reads counted\n", good, colSums(counts[-1])), sep = "")

write.csv(states, "states.csv", row.names = FALSE)
write.csv(counts[order(counts$transcript, method = "radix"), ], "counts.csv", row.names = FALSE)
