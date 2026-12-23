# The lesson in R with dplyr and ggplot2, written by us. STAR, samtools and Qualimap run in their
# containers, so Docker or Podman must be running. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

# Unpack the reads and the genome.
unzip("data/unix_lesson.zip", exdir = "data")
folder <- "data/unix_lesson"
samples <- c("Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3")
runtime <- Sys.getenv("CONTAINER", "docker")
tool <- function(image, command) {
  status <- system2(runtime, c("run", "--rm", "-v", shQuote(paste0(getwd(), ":/work")), "-w", "/work", paste0("quay.io/biocontainers/", image), command), stdout = FALSE, stderr = FALSE)
  stopifnot(status == 0)
}
STAR <- "star:2.7.11b--h5ca1c30_8"

# Build the genome index.
dir.create("results/STAR", recursive = TRUE)
reference <- paste0(folder, "/reference_data/")
tool(STAR, paste0("STAR --runMode genomeGenerate --runThreadN 4 --genomeDir results/index --outTmpDir /tmp/star --genomeFastaFiles ", reference, "chr1.fa --sjdbGTFfile ", reference, "chr1-hg19_genes.gtf --sjdbOverhang 99 --genomeSAindexNbases 12 --genomeSAsparseD 4 --limitGenomeGenerateRAM 3000000000 --outFileNamePrefix results/index_"))

# Align the reads of every sample.
for (s in samples) tool(STAR, sprintf("STAR --runThreadN 4 --genomeDir results/index --outTmpDir /tmp/star --readFilesIn %s/raw_fastq/%s.subset.fq --outFileNamePrefix results/STAR/%s_ --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes Standard --limitBAMsortRAM 1000000000", folder, s, s))

# See how many reads found a place.
mapping <- bind_rows(lapply(samples, function(s) {
  lines <- strsplit(grep("|", readLines(paste0("results/STAR/", s, "_Log.final.out")), fixed = TRUE, value = TRUE), "|", fixed = TRUE)
  names <- trimws(sapply(lines, `[`, 1))
  value <- function(name) as.numeric(sub("%", "", trimws(lines[[which(names == name)]][2])))
  data.frame(sample = s, reads = value("Number of input reads"), unique = value("Uniquely mapped reads %"), several = value("% of reads mapped to multiple loci"), too_short = value("% of reads unmapped: too short"), splices = value("Number of splices: Total"), known = value("Number of splices: Annotated (sjdb)"))
}))
with(mapping, cat(sprintf("%s: %.2f%% in one place, %.2f%% in several, %.2f%% nowhere\n", sample, unique, several, too_short), sep = ""))

# Look at a read that spans an intron.
bam <- function(s) paste0("results/STAR/", s, "_Aligned.sortedByCoord.out.bam")
tool("samtools:1.24--h9dcdb79_1", paste("samtools view -o results/Mov10_oe_1.sam", bam("Mov10_oe_1")))
alignments <- strsplit(readLines("results/Mov10_oe_1.sam"), "\t")
cigar <- sapply(alignments, `[`, 6)
one <- alignments[[grep("N", cigar)[1]]]
cat(sprintf("%s starts at %s:%s, %s\n", one[1], one[3], one[4], one[6]))
cat(sprintf("%d of %d lines have an intron in them\n", sum(grepl("N", cigar)), length(alignments)))

# Run Qualimap on two samples.
for (s in c("Irrel_kd_1", "Mov10_oe_1")) tool("qualimap:2.2.2c--hdfd78af_2", paste0("qualimap rnaseq -outdir results/qualimap/", s, " -a proportional -bam ", bam(s), " -p strand-specific-reverse -gtf ", reference, "chr1-hg19_genes.gtf --java-mem-size=2500M"))

# See where the reads fall.
unzip("data/full_qualimap.zip", exdir = "data")
reports <- c("Irrel_kd_1" = "results/qualimap/Irrel_kd_1", "Mov10_oe_1" = "results/qualimap/Mov10_oe_1", "Mov10_oe_1, all reads" = "data/Mov10_oe_1_fulldata_qualimap")
report <- function(path, name) {
  lines <- strsplit(trimws(grep(" = ", readLines(paste0(path, "/rnaseq_qc_results.txt"), warn = FALSE), fixed = TRUE, value = TRUE)), " = ", fixed = TRUE)
  trimws(Filter(\(l) trimws(l[1]) == name, lines)[[1]][2])
}
origin <- expand.grid(place = c("exonic", "intronic", "intergenic"), sample = names(reports), stringsAsFactors = FALSE)
text <- strsplit(mapply(\(s, p) report(reports[[s]], p), origin$sample, origin$place), " (", fixed = TRUE)
origin <- with(origin, data.frame(id = paste0(sample, ", ", place), sample, place, alignments = as.integer(gsub(",", "", sapply(text, `[`, 1))), percent = as.numeric(sub("%)", "", sapply(text, `[`, 2), fixed = TRUE))))
with(origin, cat(sprintf("%s: %.2f%%\n", id, percent), sep = ""))
points <- function(data, x, y, title, xlab, ylab, file) {
  picture <- ggplot(data, aes({{ x }}, {{ y }}, colour = sample)) + geom_point(size = 1.5) + labs(title = title, x = xlab, y = ylab)
  ggsave(file, picture, width = 8, height = 5, device = grDevices::svg)
}
points(origin, place, percent, "Where the reads fall", "Place", "Percent of alignments", "origin.svg")

# Follow the coverage along the genes.
coverage <- bind_rows(lapply(names(reports), function(s) {
  rows <- read.delim(paste0(reports[[s]], "/raw_data_qualimapReport/coverage_profile_along_genes_(total).txt"), header = FALSE, comment.char = "#")
  data.frame(id = paste0(s, ", ", rows$V1), sample = s, position = rows$V1, coverage = round(rows$V2 / mean(rows$V2), 4))
}))
points(coverage, position, coverage, "Coverage along the genes", "Position in the gene, % from the 5' end", "Coverage (1 = average)", "coverage.svg")
bias <- bind_rows(lapply(names(reports), \(s) data.frame(sample = s, five_prime = as.numeric(report(reports[[s]], "5' bias")), three_prime = as.numeric(report(reports[[s]], "3' bias")), ratio = as.numeric(report(reports[[s]], "5'-3' bias")))))
with(bias, cat(sprintf("%s: 5' %.2f, 3' %.2f, ratio %.2f\n", sample, five_prime, three_prime, ratio), sep = ""))

write.csv(mapping, "mapping.csv", row.names = FALSE)
write.csv(origin, "origin.csv", row.names = FALSE)
write.csv(coverage, "coverage.csv", row.names = FALSE)
write.csv(bias, "bias.csv", row.names = FALSE)
