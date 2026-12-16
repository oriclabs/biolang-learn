# The variants tutorial with Bioconductor's VariantAnnotation and
# GenomicRanges: the expected output.
# https://biolang.dev/docs/tutorials/variant-analysis.html
suppressPackageStartupMessages(library(VariantAnnotation))

# A count of each value, most frequent first: "chr1 6, chr2 3".
counts <- function(x) {
  n <- table(factor(x, unique(x)))
  n <- n[order(-n)]
  paste(names(n), n, collapse = ", ")
}

# Step 1: read the file
variants <- readVcf("data/patient.vcf")
genotype <- geno(variants)$GT[, 1]
cat(sprintf("variants %d\n", length(variants)))
cat(sprintf("first %s:%d %s>%s\n", seqnames(variants)[1], start(variants)[1], ref(variants)[1], alt(variants)[[1]]))
cat(sprintf("quality %.0f genotype %s\n", qual(variants)[1], genotype[1]))

# Step 2: what kinds are there?
each <- expand(variants) # one row for each new allele
cat(sprintf("SNPs %d indels %d\n", sum(isSNV(each)), sum(isIndel(each))))
cat(sprintf("places with two new alleles %d\n", sum(lengths(alt(variants)) == 2)))

# Step 3: keep the calls you can trust
passed <- variants[filt(variants) == "PASS"]
good <- passed[qual(passed) >= 30]
cat(sprintf("passed %d\n", length(passed)))
cat(sprintf("quality 30 or more %d\n", length(good)))

# Step 4: how many reads are behind each one?
depth <- info(good)$DP
few <- good[depth < 10]
cat(sprintf("too few reads %s:%d %d\n", seqnames(few), start(few), info(few)$DP), sep = "")
kept <- good[depth >= 10]
cat(sprintf("mean depth %.1f\n", mean(depth)))
cat(sprintf("kept %d\n", length(kept)))

# Step 5: transitions and transversions
each <- expand(kept)
ti <- sum(isTransition(each))
tv <- sum(isSNV(each)) - ti
cat(sprintf("transitions %d transversions %d ratio %.2f\n", ti, tv, ti / tv))

# Step 6: one copy or both?
genotype <- geno(kept)$GT[, 1]
two <- sum(genotype == "1/1")
cat(sprintf("genotypes %s\n", counts(genotype)))
cat(sprintf("heterozygous to homozygous %.2f\n", (length(genotype) - two) / two))

# Step 7: count for each chromosome
cat(sprintf("%s\n", counts(as.character(seqnames(kept)))))

# Step 8: which genes are they in?
genes <- GRanges(
  c("chr1", "chr1", "chr2", "chrX"),
  IRanges(c(10001, 12401, 23501, 33501), c(10800, 14200, 26000, 35000)), # GRanges count from 1
  gene = c("GENE1", "GENE2", "GENE3", "GENE4")
)
hits <- suppressWarnings(findOverlaps(resize(rowRanges(kept), 1), genes))
cat(sprintf("in a gene %d of %d\n", length(hits), length(kept)))
cat(sprintf("%s\n", counts(genes$gene[subjectHits(hits)])))

# Step 9: save the good ones
invisible(writeVcf(kept, "out/bioconductor-kept.vcf"))
cat(sprintf("saved %d variants\n", length(readVcf("out/bioconductor-kept.vcf"))))
