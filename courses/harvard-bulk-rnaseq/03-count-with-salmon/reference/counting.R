# The lesson in R with dplyr and ggplot2, written by us. Salmon runs in its container, so Docker or
# Podman must be running. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

# Unpack the reads and the genome.
unzip("data/unix_lesson.zip", exdir = "data")
folder <- "data/unix_lesson"
samples <- c("Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3")
chr1 <- readLines(paste0(folder, "/reference_data/chr1.fa"))[-1]
cat(sprintf("chromosome 1: %d bases\n", sum(nchar(chr1))))

# Cut the transcripts out of the genome.
# A transcript is its exons, joined in order; on the minus strand, turned around.
width <- nchar(chr1[1])
cut <- function(first, last) {  # positions from 0, the last one not included
  lines <- first %/% width + 1
  text <- paste(chr1[lines:((last - 1) %/% width + 1)], collapse = "")
  substr(text, first %% width + 1, first %% width + last - first)
}
gtf <- read.table(paste0(folder, "/reference_data/chr1-hg19_genes.gtf"), sep = "\t", quote = "", comment.char = "")
named <- function(text, key) sub(paste0('.*', key, ' "([^"]*)".*'), "\\1", text)
exons <- gtf |> filter(V3 == "exon") |>
  transmute(from = V4, to = V5, strand = V7, gene = named(V9, "gene_id"), transcript = named(V9, "transcript_id"))
turned <- function(seq) paste(rev(strsplit(chartr("ACGT", "TGCA", seq), "")[[1]]), collapse = "")
exons$seq <- toupper(mapply(cut, exons$from - 1, exons$to))
transcripts <- exons |> distinct(transcript, from, to, .keep_all = TRUE) |> arrange(transcript, from) |>
  group_by(transcript) |>
  summarise(gene = first(gene), exons = n(), strand = first(strand), seq = paste(seq, collapse = "")) |>
  mutate(length = nchar(seq), seq = ifelse(strand == "-", sapply(seq, turned), seq))
transcripts <- transcripts[order(transcripts$transcript, method = "radix"), ]
cat(sprintf("%d transcripts of %d genes\n", nrow(transcripts), n_distinct(transcripts$gene)))
dir.create("results")
write_fasta <- function(names, seqs, file) {
  out <- file(file, "wb"); on.exit(close(out))
  writeLines(paste0(">", names, "\n", seqs), out, sep = "\n")
}
write_fasta(transcripts$transcript, transcripts$seq, "results/human.fa")

# Build the index.
runtime <- Sys.getenv("CONTAINER", "docker")
salmon <- function(...) {
  status <- system2(runtime, c("run", "--rm", "-v", shQuote(paste0(getwd(), ":/work")), "-w", "/work",
                               "quay.io/biocontainers/salmon:1.10.3--h45fbf2d_5", "salmon", ...), stdout = FALSE, stderr = FALSE)
  stopifnot(status == 0)
}
salmon("index", "-t", "results/human.fa", "-i", "results/human_index", "-k", "31")

# Count the reads of every sample.
quantify <- function(index, out) {
  results <- lapply(samples, function(s) {
    to <- paste0("results/", out, "/", s)
    salmon("quant", "-i", paste0("results/", index), "-l", "A", "-r", paste0(folder, "/raw_fastq/", s, ".subset.fq"),
           "-o", to, "--useVBOpt", "--validateMappings", "-p", "1")
    about <- paste(readLines(paste0(to, "/aux_info/meta_info.json"), warn = FALSE), collapse = " ")
    value <- function(key) as.numeric(sub(paste0('.*"', key, '": ([0-9.]+).*'), "\\1", about))
    list(library = sub('.*"library_types": \\[ *"([A-Z]+)".*', "\\1", about), reads = value("num_processed"),
         percent = round(value("num_mapped") / value("num_processed") * 100, 1),
         rows = read.delim(paste0(to, "/quant.sf")))
  })
  setNames(results, samples)
}
human <- quantify("human_index", "human")
for (s in samples) with(human[[s]], cat(sprintf("%s: %.1f%% of %d reads mapped, library %s\n", s, percent, reads, library)))

# Read what Salmon writes.
one <- human$Mov10_oe_1$rows
top <- slice_max(one, TPM, n = 5)
with(top, cat(sprintf("%s: length %d, %.0f reads, TPM %.0f\n", Name, Length, NumReads, TPM), sep = ""))
# TPM: reads for each base of the transcript, scaled so that a sample adds up to a million.
density <- sum(one$NumReads / one$EffectiveLength)
by_hand <- top$NumReads[1] / top$EffectiveLength[1] / density * 1e6
cat(sprintf("all TPM together: %.0f; %s by hand %.0f, by Salmon %.0f\n", sum(one$TPM), top$Name[1], by_hand, top$TPM[1]))

# Add the gene that was put into the cells.
mouse <- paste(readLines("data/mouse_mov10.fa")[-1], collapse = "")
write_fasta(c(transcripts$transcript, "mouse_Mov10"), c(transcripts$seq, mouse), "results/both.fa")
salmon("index", "-t", "results/both.fa", "-i", "results/both_index", "-k", "31")
both <- quantify("both_index", "both")
mapping <- data.frame(sample = samples, reads = sapply(human, `[[`, "reads"), human_only = sapply(human, `[[`, "percent"), with_mouse = sapply(both, `[[`, "percent"))
with(mapping, cat(sprintf("%s: %.1f%% before, %.1f%% after\n", sample, human_only, with_mouse), sep = ""))
points <- data.frame(sample = rep(samples, 2), index = rep(c("human only", "with mouse Mov10"), each = 6), percent = c(mapping$human_only, mapping$with_mouse))
picture <- ggplot(points, aes(sample, percent, colour = index)) + geom_point(size = 2) + labs(title = "Reads that found their transcript", x = "Sample", y = "Percent of reads")
ggsave("mapped.svg", picture, width = 8, height = 5, device = grDevices::svg)

# See where the added gene's reads had gone.
reads_of <- function(result, names) round(sum(result$rows$NumReads[result$rows$Name %in% names]))
human_mov10 <- transcripts$transcript[transcripts$gene == "MOV10"]
mov10 <- data.frame(sample = samples, before = sapply(human, reads_of, human_mov10), human = sapply(both, reads_of, human_mov10), mouse = sapply(both, reads_of, "mouse_Mov10"))
with(mov10, cat(sprintf("%s: %.0f reads before; now %.0f human and %.0f mouse\n", sample, before, human, mouse), sep = ""))

# Add the transcripts up to genes.
gene_of <- c(setNames(transcripts$gene, transcripts$transcript), mouse_Mov10 = "mouse Mov10")
sums <- sapply(both, function(result) tapply(result$rows$NumReads, gene_of[result$rows$Name], sum))
counts <- data.frame(gene = rownames(sums), round(sums, 3))[order(rownames(sums), method = "radix"), ]
cat(sprintf("%d genes, %d with reads\n", nrow(counts), sum(rowSums(counts[-1]) > 0)))

write.csv(transcripts[c("transcript", "gene", "exons", "length")], "transcripts.csv", row.names = FALSE)
write.csv(mapping, "mapping.csv", row.names = FALSE)
write.csv(mov10, "mov10.csv", row.names = FALSE)
write.csv(counts, "gene_counts.csv", row.names = FALSE)
