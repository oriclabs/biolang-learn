# Variant calling without BioLang: the course's tools, bwa, samtools and bcftools, run in their
# BioContainers images from R, and Bioconductor's Rsamtools, VariantAnnotation and Gviz reading
# and drawing what they write.
suppressPackageStartupMessages({
  library(Biostrings)
  library(Rsamtools)
  library(VariantAnnotation)
  library(Gviz)
  library(GenomicAlignments)
})

# Download the reference genome.
# The download is the gzipped FASTA from NCBI; the course unpacks it into data/ref_genome.
dir.create("data/ref_genome", recursive = TRUE, showWarnings = FALSE)
writeLines(readLines(gzfile("data/ecoli_rel606.fasta.gz")), "data/ref_genome/ecoli_rel606.fasta")
genome <- readDNAStringSet("data/ref_genome/ecoli_rel606.fasta")
cat(sprintf("%s %d bases\n", names(genome), width(genome)))

# Unpack the small trimmed reads.
# A subset of the trimmed reads of the last lesson, 175,000 pairs a sample, from the course's
# figshare archive.
untar("data/sub.tar.gz", exdir = "data")
invisible(file.rename("data/sub", "data/trimmed_fastq_small"))
for (f in sort(list.files("data/trimmed_fastq_small", full.names = TRUE))) {
  cat(sprintf("%s %.1fM\n", basename(f), round(file.size(f) / 1048576, 1)))
}

# Make the results folders.
for (d in c("sam", "bam", "bcf", "vcf")) dir.create(file.path("results", d), recursive = TRUE, showWarnings = FALSE)

# Find the tools.
# Each tool runs in its BioContainers image, at the versions the course's output shows.
runtime <- Find(function(r) nzchar(Sys.which(r)) && system2(r, "version", stdout = FALSE, stderr = FALSE) == 0, c("docker", "podman"))
if (is.null(runtime)) stop("No container runtime found: install Docker or Podman, and start it.")
pinned <- c(bwa = "0.7.17--he4a0461_11", samtools = "1.9--h10a08f8_12", bcftools = "1.8--h4da6232_3", perl = "5.32")
image <- sprintf("quay.io/biocontainers/%s:%s", names(pinned), pinned)
names(image) <- names(pinned)
for (i in image) system2(runtime, c("pull", "-q", i), stdout = FALSE)
# The folder is mounted at /data in the container, as BioLang does; the output and the
# messages come back as text.
run <- function(tool, command, env = character()) {
  out <- tempfile(); err <- tempfile()
  status <- system2(runtime, c("run", "--rm", "-v", shQuote(paste0(normalizePath("."), ":/data")), "-w", "/data",
                               if (length(env)) as.vector(rbind("-e", env)), image[[tool]], "sh", "-c", shQuote(command)), stdout = out, stderr = err)
  if (status != 0) stop(sprintf("%s failed: %s", tool, paste(readLines(err), collapse = "\n")))
  invisible(list(stdout = readLines(out), stderr = readLines(err)))
}
cat(sprintf("runtime: %s\n", runtime))
cat(image, sep = "\n")

# Index the reference genome.
indexed <- run("bwa", "bwa index data/ref_genome/ecoli_rel606.fasta")
cat(grep("^\\[main\\] (Version|CMD)", indexed$stderr, value = TRUE), sep = "\n")
cat(sort(basename(Sys.glob("data/ref_genome/ecoli_rel606.fasta.*"))), sep = "\n")

# Align the reads to the reference genome.
aligned <- run("bwa", "bwa mem data/ref_genome/ecoli_rel606.fasta data/trimmed_fastq_small/SRR2584866_1.trim.sub.fastq data/trimmed_fastq_small/SRR2584866_2.trim.sub.fastq > results/sam/SRR2584866.aligned.sam")
cat(grep("candidate unique pairs", aligned$stderr, value = TRUE)[1], "\n", sep = "")
cat(grep("^\\[main\\] Version", aligned$stderr, value = TRUE)[1], "\n", sep = "")
sam <- readLines("results/sam/SRR2584866.aligned.sam")
cat(sprintf("SAM records: %d\n", sum(!startsWith(sam, "@"))))

# Convert the SAM file to BAM.
run("samtools", "samtools view -S -b results/sam/SRR2584866.aligned.sam > results/bam/SRR2584866.aligned.bam")
cat(sprintf("SAM %.1fM, BAM %.1fM\n", file.size("results/sam/SRR2584866.aligned.sam") / 1048576, file.size("results/bam/SRR2584866.aligned.bam") / 1048576))

# Sort the BAM file by coordinates.
run("samtools", "samtools sort -o results/bam/SRR2584866.aligned.sorted.bam results/bam/SRR2584866.aligned.bam")
bam <- "results/bam/SRR2584866.aligned.sorted.bam"
reads <- scanBam(bam, param = ScanBamParam(what = c("flag", "pos")))[[1]]
placed <- reads$pos[bitwAnd(reads$flag, 4) == 0]
cat(sprintf("first five positions %s; last %d\n", paste(head(placed, 5), collapse = " "), tail(placed, 1)))
cat(sprintf("%d unmapped reads at the end\n", length(reads$flag) - length(placed)))

# Count the alignments with flagstat.
# samtools' counts, then the same counts from Rsamtools reading the BAM file's flags.
flags <- run("samtools", sprintf("samtools flagstat %s", bam))$stdout
cat(flags, sep = "\n")
count <- function(what) as.integer(sub(" .*", "", grep(what, flags, value = TRUE, fixed = TRUE)[1]))
has <- function(bit) bitwAnd(reads$flag, bit) != 0
primary <- !has(256) & !has(2048)
paired <- primary & has(1)
flagstats <- data.frame(
  measure = c("in total", "secondary", "supplementary", "duplicates", "mapped", "paired in sequencing", "read1", "read2", "properly paired"),
  samtools = sapply(c(" in total", " secondary", " supplementary", " duplicates", " mapped (", " paired in sequencing", " read1", " read2", " properly paired"), count),
  read = c(length(reads$flag), sum(has(256)), sum(has(2048)), sum(has(1024)), sum(!has(4)), sum(paired), sum(paired & has(64)),
           sum(paired & has(128)), sum(paired & has(2) & !has(4))))
cat(sprintf("flagstat the same: %s\n", tolower(all(flagstats$samtools == flagstats$read))))

# Calculate the read coverage of positions in the genome.
run("bcftools", sprintf("bcftools mpileup -O b -o results/bcf/SRR2584866_raw.bcf -f data/ref_genome/ecoli_rel606.fasta %s", bam))
cat(sprintf("raw BCF %.1fM\n", file.size("results/bcf/SRR2584866_raw.bcf") / 1048576))
wanted <- scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE, isNotPassingQualityControls = FALSE, isDuplicate = FALSE)
counted <- ScanBamParam(flag = wanted)
plain <- PileupParam(max_depth = 1e6, min_base_quality = 0, min_mapq = 0, min_nucleotide_depth = 0, min_minor_allele_depth = 0,
                     distinguish_strands = FALSE, distinguish_nucleotides = FALSE, include_deletions = FALSE, include_insertions = FALSE)
# The bases each read lines up with the genome; deletions and skips add nothing, as in samtools.
depth <- coverage(readGAlignments(bam, param = counted), drop.D.ranges = TRUE)[["CP000819.1"]]
covered <- sum(runLength(depth)[runValue(depth) > 0])
cat(sprintf("mean depth %.2f, %d of %d positions covered (%.2f%%)\n", sum(depth) / width(genome), covered, width(genome), covered / width(genome) * 100))

# Detect the single nucleotide variants.
run("bcftools", "bcftools call --ploidy 1 -m -v -o results/vcf/SRR2584866_variants.vcf results/bcf/SRR2584866_raw.bcf")
called <- readVcf("results/vcf/SRR2584866_variants.vcf")
indel <- !is.na(info(called)$INDEL) & info(called)$INDEL
cat(sprintf("variants called %d: %d SNPs, %d indels\n", length(called), sum(!indel), sum(indel)))

# Filter and report the SNV variants in variant calling format.
# vcfutils.pl comes with bcftools and is a Perl script; the bcftools image has no Perl, so the
# script is copied out of it and run in the Perl image.
run("bcftools", "cp /usr/local/bin/vcfutils.pl results/vcfutils.pl")
run("perl", "perl results/vcfutils.pl varFilter results/vcf/SRR2584866_variants.vcf > results/vcf/SRR2584866_final_variants.vcf")
final <- readVcf("results/vcf/SRR2584866_final_variants.vcf")
cat(sprintf("variants after filtering %d\n", length(final)))

# Of varFilter's rules, the one these calls fail is its minimum of 2 reads with the other
# base, from DP4's last two numbers (alternate reads on the forward and reverse strands).
alt_reads <- sapply(info(called)$DP4, function(d) d[3] + d[4])
kept <- called[alt_reads >= 2]
dropped <- called[alt_reads < 2]
cat(sprintf("at least 2 alternate reads: %d; the same as varFilter's: %s\n", length(kept), tolower(identical(start(kept), start(final)))))
for (i in seq_along(dropped)) {
  cat(sprintf("dropped %d %s>%s QUAL %s DP %d DP4 %s\n", start(dropped)[i], as.character(ref(dropped)[i]),
              as.character(unlist(alt(dropped)[i])), format(qual(dropped)[i]), info(dropped)$DP[i], paste(info(dropped)$DP4[[i]], collapse = ",")))
}

# Compare transitions and transversions.
tstv <- function(path) {
  f <- strsplit(grep("^TSTV\t", run("bcftools", sprintf("bcftools stats %s", path))$stdout, value = TRUE), "\t")[[1]]
  list(ts = as.integer(f[3]), tv = as.integer(f[4]), ratio = as.numeric(f[5]))
}
transition <- function(r, a) paste0(r, a) %in% c("AG", "GA", "CT", "TC")
ts_tv <- do.call(rbind, lapply(list(list("SRR2584866_variants.vcf", called), list("SRR2584866_final_variants.vcf", final)), function(p) {
  tool <- tstv(file.path("results/vcf", p[[1]]))
  v <- p[[2]]
  snp <- isSNV(v)
  ts <- sum(transition(as.character(ref(v)[snp]), as.character(unlist(alt(v)[snp]))))
  tv <- sum(snp) - ts
  cat(sprintf("%s: bcftools ts %d tv %d ts/tv %s; R ts %d tv %d ts/tv %.2f\n", p[[1]], tool$ts, tool$tv, format(tool$ratio), ts, tv, ts / tv))
  data.frame(file = p[[1]], ts = ts, tv = tv, ratio = round(ts / tv, 2), bcftools_ratio = tool$ratio)
}))

# Explore the VCF format.
header <- grep("^##", readLines("results/vcf/SRR2584866_final_variants.vcf"), value = TRUE)
cat(grep("^##(fileformat|contig|bcftoolsVersion)", header, value = TRUE), sep = "\n")
cat(sprintf("%d header lines\n", length(header)))
rows <- data.frame(pos = start(final), chrom = as.character(seqnames(final)), ref = as.character(ref(final)),
                   alt = as.character(unlist(alt(final))), qual = qual(final), dp = info(final)$DP, mq = info(final)$MQ)
print(head(rows, 12), row.names = FALSE)

# Index the BAM file.
run("samtools", sprintf("samtools index %s", bam))
cat(sprintf("index %s.bai %d bytes\n", basename(bam), file.size(paste0(bam, ".bai"))))

# View the alignment with tview.
# tview is interactive; -d T prints one screen as text instead, from the position given.
view <- run("samtools", sprintf("samtools tview -d T -p CP000819.1:4377235 %s data/ref_genome/ecoli_rel606.fasta", bam), env = "COLUMNS=130")
cat(head(view$stdout, 12), sep = "\n")

# The bases the reads hold at 4377265, the course's exercise, and the genome's base there.
at <- pileup(bam, scanBamParam = ScanBamParam(which = GRanges("CP000819.1", IRanges(4377265, 4377265)), flag = wanted),
             pileupParam = PileupParam(max_depth = 1e6, min_base_quality = 0, min_mapq = 0, distinguish_strands = FALSE, include_deletions = FALSE, include_insertions = FALSE))
base <- function(b) sum(at$count[at$nucleotide == b])
cat(sprintf("4377265: reference %s, reads A %d C %d G %d T %d\n", as.character(subseq(genome[[1]], 4377265, 4377265)), base("A"), base("C"), base("G"), base("T")))

# Draw the alignment as IGV shows it.
# IGV is a desktop program; this draws its view of the variant at 4377265 from the same files:
# the depth at each position, the reads as arrows along their strand, and the filtered variants.
left <- 4377215
right <- 4377315
window <- GRanges("CP000819.1", IRanges(left, right))
cover <- pileup(bam, scanBamParam = ScanBamParam(which = window, flag = wanted), pileupParam = plain)
cover <- cover[cover$pos >= left & cover$pos <= right, ]
coverage <- data.frame(pos = left:right, depth = 0L)
coverage$depth[match(cover$pos, coverage$pos)] <- cover$count
reads_gr <- granges(readGAlignments(bam, param = ScanBamParam(which = window, flag = scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE))))
marks <- final[start(final) >= left & start(final) <= right]
options(ucscChromosomeNames = FALSE)
svg("igv.svg", width = 7, height = 7)
plotTracks(list(
  GenomeAxisTrack(),
  AnnotationTrack(rowRanges(marks), name = "variants", group = paste0(as.character(ref(marks)), ">", as.character(unlist(alt(marks)))),
                  feature = rep("variant", length(marks)), groupAnnotation = "group"),
  DataTrack(GRanges("CP000819.1", IRanges(coverage$pos, coverage$pos)), data = coverage$depth, type = "h", name = "coverage", col = "grey"),
  AnnotationTrack(reads_gr, name = "reads", feature = rep("read", length(reads_gr)))),
  from = left, to = right, variant = "darkblue", read = "grey")
invisible(dev.off())
cat(sprintf("%d reads drawn, %d variant\n", length(reads_gr), length(marks)))

# Save the results.
write.csv(flagstats, "flagstat.csv", row.names = FALSE)
write.csv(ts_tv, "tstv.csv", row.names = FALSE)
write.csv(rows, "variants.csv", row.names = FALSE)
write.csv(data.frame(pos = start(dropped), chrom = as.character(seqnames(dropped)), ref = as.character(ref(dropped)),
                     alt = as.character(unlist(alt(dropped))), qual = qual(dropped), dp = info(dropped)$DP, alt_reads = alt_reads[alt_reads < 2]),
          "filtered_out.csv", row.names = FALSE)
write.csv(coverage, "coverage.csv", row.names = FALSE)
cat("saved flagstat.csv, tstv.csv, variants.csv, filtered_out.csv, coverage.csv and igv.svg\n")
