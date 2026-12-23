# The lesson in R with dplyr and ggplot2, written by us. The tools run in their containers, so Docker
# or Podman must be running. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(tidyr)})

# Unpack the reads and the genome.
unzip("data/unix_lesson.zip", exdir = "data")
ref <- "data/unix_lesson/reference_data/"
raw <- "data/unix_lesson/raw_fastq/"
samples <- c("Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3")
runtime <- Sys.getenv("CONTAINER", "docker")
tool <- function(image, command) {
  status <- system2(runtime, c("run", "--rm", "-v", shQuote(paste0(getwd(), ":/work")), "-w", "/work", paste0("quay.io/biocontainers/", image), command), stdout = FALSE, stderr = FALSE)
  stopifnot(status == 0)
}

# Run the four tools on every sample.
for (folder in c("results/fastqc", "results/STAR", "results/salmon", "index")) dir.create(folder, recursive = TRUE)
tool("fastqc:0.12.1--hdfd78af_0", paste("fastqc -t 3 -o results/fastqc", paste0(raw, samples, ".subset.fq", collapse = " ")))
STAR <- "star:2.7.11b--h5ca1c30_8"
SALMON <- "salmon:1.10.3--h45fbf2d_5"
tool(STAR, paste0("STAR --runMode genomeGenerate --runThreadN 4 --genomeDir index/star --outTmpDir /tmp/star --genomeFastaFiles ", ref, "chr1.fa --sjdbGTFfile ", ref, "chr1-hg19_genes.gtf --sjdbOverhang 99 --genomeSAindexNbases 12 --genomeSAsparseD 4 --limitGenomeGenerateRAM 3000000000 --outFileNamePrefix index/star_"))
tool("gffread:0.12.7--h077b44d_6", paste0("gffread -w index/transcripts.fa -g ", ref, "chr1.fa ", ref, "chr1-hg19_genes.gtf"))
tool(SALMON, "salmon index -t index/transcripts.fa -i index/salmon -k 31")
for (s in samples) {
  fq <- paste0(raw, s, ".subset.fq")
  tool(STAR, paste0("STAR --runThreadN 4 --genomeDir index/star --outTmpDir /tmp/star --readFilesIn ", fq, " --outFileNamePrefix results/STAR/", s, "_ --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes Standard --limitBAMsortRAM 1000000000"))
  tool("qualimap:2.2.2c--hdfd78af_2", paste0("qualimap rnaseq -outdir results/qualimap/", s, " -a proportional -bam results/STAR/", s, "_Aligned.sortedByCoord.out.bam -p strand-specific-reverse -gtf ", ref, "chr1-hg19_genes.gtf --java-mem-size=2500M"))
  tool(SALMON, paste0("salmon quant -i index/salmon -l A -r ", fq, " -o results/salmon/", s, " --useVBOpt --validateMappings -p 1"))
}

# Gather everything with MultiQC.
writeLines(c('extra_fn_clean_exts: [".subset"]', "no_version_check: true"), "multiqc_config.yaml")
tool("multiqc:1.33--pyhdfd78af_0", "multiqc -n report -o multiqc results")
gathered <- read.delim("multiqc/report_data/multiqc_general_stats.txt", check.names = FALSE)
cat(sprintf("%d samples, %d numbers for each\n", nrow(gathered), ncol(gathered) - 1))

# Put the samples side by side.
small <- with(gathered, data.frame(sample = Sample, million_reads = round(`fastqc-total_sequences`, 3), duplicates = round(`fastqc-percent_duplicates`, 1), gc = round(`fastqc-percent_gc`),
  star = round(`star-uniquely_mapped_percent`, 2), salmon = round(`salmon-percent_mapped`, 2), bias = round(`qualimap_rnaseq-5_3_bias`, 2)))
with(small, cat(sprintf("%s: STAR %.1f%%, Salmon %.1f%%, duplicates %.1f%%, GC %.0f%%, bias %.2f\n", sample, star, salmon, duplicates, gc, bias), sep = ""))
save <- function(picture, title, xlab, ylab, file) ggsave(file, picture + geom_point(size = 1.5) + labs(title = title, x = xlab, y = ylab), width = 8, height = 5, device = grDevices::svg)
mapped <- function(rows, title, file) {
  long <- pivot_longer(rename(rows, STAR = star, Salmon = salmon), c(STAR, Salmon), names_to = "tool", values_to = "percent")
  save(ggplot(long, aes(sample, percent, colour = tool)), title, "Sample", "Percent of reads", file)
}
mapped(small, "Reads that found a place, small files", "small.svg")

# Read the course's report of all the reads.
unzip("data/full_report.zip", exdir = "data")
page <- paste(readLines("data/multiqc_report_rnaseq.html", warn = FALSE, encoding = "UTF-8"), collapse = "\n")
stats <- strsplit(strsplit(page, 'id="general_stats_table"', fixed = TRUE)[[1]][2], "</table>", fixed = TRUE)[[1]][1]
rows <- strsplit(stats, 'data-original-sn="', fixed = TRUE)[[1]][-1]
full <- bind_rows(lapply(rows, function(row) {
  cells <- strsplit(row, "<td", fixed = TRUE)[[1]][-1]
  v <- ifelse(grepl('class="val">', cells, fixed = TRUE), sub('.*class="val">([0-9.]+).*', "\\1", cells), NA)
  v <- as.numeric(v)
  data.frame(sample = sub('".*', "", row), million_reads = v[11], duplicates = v[7], gc = v[8], star = v[5], salmon = v[3], bias = v[1])
}))
with(full, cat(sprintf("%s: %.1f million reads, STAR %.1f%%, Salmon %.1f%%, duplicates %.1f%%\n", sample, million_reads, star, salmon, duplicates), sep = ""))
mapped(full, "Reads that found a place, all reads", "full.svg")

# Judge every sample.
origin <- read.delim("multiqc/report_data/qualimap_genomic_origin.txt") |> mutate(total = Exonic + Intronic + Intergenic) |>
  transmute(sample = Sample, exonic = round(Exonic / total * 100, 1), intronic = round(Intronic / total * 100, 1), intergenic = round(Intergenic / total * 100, 1))
yes <- function(ok) ifelse(ok, "yes", "no")
judged <- data.frame(sample = small$sample, mapped = yes(small$star >= 75), exons = yes(origin$exonic > 60), no_dna = yes(origin$intergenic < 30), no_bias = yes(small$bias > 0.5 & small$bias < 2))
with(judged, cat(sprintf("%s: enough mapped %s, mostly exons %s, no DNA %s, no bias %s\n", sample, mapped, exons, no_dna, no_bias), sep = ""))

# Look for contamination and bias.
places <- pivot_longer(origin, -sample, names_to = "place", values_to = "percent") |> mutate(id = paste0(sample, ", ", place), .before = 1)
save(ggplot(places, aes(sample, percent, colour = place)), "Where the reads fall", "Sample", "Percent of alignments", "origin.svg")
coverage <- bind_rows(lapply(samples, function(s) {
  rows <- read.delim(paste0("results/qualimap/", s, "/raw_data_qualimapReport/coverage_profile_along_genes_(total).txt"), header = FALSE, comment.char = "#")
  data.frame(sample = s, position = rows$V1, coverage = rows$V2 / mean(rows$V2))
}))
save(ggplot(coverage, aes(position, coverage, colour = sample)), "Coverage along the genes", "Position in the gene, % from the 5' end", "Coverage (1 = average)", "coverage.svg")

write.csv(small, "small.csv", row.names = FALSE, na = "")
write.csv(full, "full.csv", row.names = FALSE, na = "")
write.csv(places, "origin.csv", row.names = FALSE)
write.csv(judged, "judged.csv", row.names = FALSE)
