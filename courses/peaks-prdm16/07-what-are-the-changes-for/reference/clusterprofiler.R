# The course's own code (lesson 07 and its answer key), each figure saved, and the tables the other programs write.
# Changed: the sites and the two lists come from the course's files, so that every program starts from the same;
# set.seed(1) before the networks, whose places are random.
suppressPackageStartupMessages({
  library(GenomicRanges); library(ChIPseeker); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
  library(clusterProfiler); library(enrichplot); library(ggplot2); library(dplyr)
})
draw <- function(file, plot, w = 7, h = 5) { svg(file, w, h); print(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, na = "")

# Read the sites and what became of them.
sites <- readRDS("data/dbObj.rds")$peaks[[1]][, c("Chr", "Start", "End")]
listed <- function(file) { t <- read.table(file); paste(t[[1]], t[[2]]) }
place <- paste(sites$Chr, sites$Start)
change <- ifelse(place %in% listed("data/cKO_enriched.bed"), "up", ifelse(place %in% listed("data/WT_enriched.bed"), "down", "same"))
res_deseq <- GRanges(sites$Chr, IRanges(sites$Start, sites$End), change = change)
cat(sprintf("%d sites: %d stronger in cKO, %d weaker\n", length(place), sum(change == "up"), sum(change == "down")))

# Name the nearest gene of every site.
annot_res_all <- annotatePeak(res_deseq, tssRegion = c(-3000, 3000), TxDb = TxDb.Mmusculus.UCSC.mm10.knownGene,
                              annoDb = "org.Mm.eg.db", verbose = FALSE)
annot_res_all_df <- as.data.frame(annot_res_all)
cat(sprintf("%d sites annotated, %d genes\n", nrow(annot_res_all_df), n_distinct(annot_res_all_df$geneId)))

# Draw where the sites lie.
# Asking for the same three subsets as the course: changed, up and down.
annot_sig_all <- subset(annot_res_all, change != "same")
annot_sig_up <- subset(annot_res_all, change == "up")
annot_sig_down <- subset(annot_res_all, change == "down")
groups <- list(all = annot_res_all, changed = annot_sig_all, up = annot_sig_up, down = annot_sig_down)
titles <- c(all = "", changed = " in significant peaks", up = " in upregulated peaks", down = " in downregulated peaks")
for (n in names(groups)) {
  draw(paste0("features_", n, ".svg"), plotAnnoBar(groups[[n]], title = if (n == "all") "Feature Distribution" else paste0("Feature distribution", titles[n])))
}
shares <- bind_rows(lapply(names(groups), function(n) data.frame(key = paste(n, groups[[n]]@annoStat$Feature), percent = groups[[n]]@annoStat$Frequency)))
save(shares, "features.csv")

# Draw how far the sites are from the start of a gene.
for (n in names(groups)) {
  draw(paste0("distance_", n, ".svg"), plotDistToTSS(groups[[n]], title = paste0("Distribution of transcription factor-binding loci relative to TSS", titles[n])))
}
# plotDistToTSS keeps its numbers to itself, so they are counted here as it counts them.
bins <- c("0-1 kb", "1-3 kb", "3-5 kb", "5-10 kb", "10-100 kb", ">100 kb")
distances <- bind_rows(lapply(names(groups), function(n) {
  d <- groups[[n]]@anno$distanceToTSS
  bin <- cut(abs(d), c(0, 1000, 3000, 5000, 10000, 1e5, Inf), labels = bins, include.lowest = TRUE)
  side <- function(s) as.vector(table(bin[sign(d) == s]) + table(bin[d == 0]) / 2) / length(d) * 100
  data.frame(key = paste(n, rep(c("upstream", "downstream"), each = 6), bins), percent = c(side(-1), side(1)))
}))
save(distances, "distances.csv")

# Test which processes the genes near the stronger sites belong to.
background_set <- as.character(annot_res_all_df$geneId)
sigUp_genes <- as.character(filter(annot_res_all_df, change == "up")$geneId)
sigDown_genes <- as.character(filter(annot_res_all_df, change == "down")$geneId)
go_ORA_Up <- enrichGO(gene = sigUp_genes, universe = background_set, keyType = "ENTREZID", OrgDb = org.Mm.eg.db,
                      ont = "ALL", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
go_ORA_Up_df <- data.frame(go_ORA_Up)
keep <- c("ID", "ONTOLOGY", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "Count")
save(go_ORA_Up_df[, keep], "stronger.csv")
cat(sprintf("stronger: %d genes, %d terms\n", n_distinct(sigUp_genes), nrow(go_ORA_Up_df)))
print(head(go_ORA_Up_df[, c("ONTOLOGY", "Description", "GeneRatio", "BgRatio", "p.adjust")], 10), row.names = FALSE)

# Draw the terms.
draw("dotplot_up.svg", dotplot(go_ORA_Up), 7, 6)
network <- function(result, file) {
  result <- pairwise_termsim(result)
  set.seed(1)
  draw(file, emapplot(result), 9, 8)
  sim <- result@termsim; sim[is.na(sim)] <- 0; sim <- pmax(sim, t(sim))
  at <- which(upper.tri(sim) & sim >= 0.2, arr.ind = TRUE)
  data.frame(pair = apply(cbind(rownames(sim)[at[, 1]], colnames(sim)[at[, 2]]), 1, function(p) paste(sort(p, method = "radix"), collapse = " - ")), weight = sim[at])
}
links <- network(go_ORA_Up, "network_up.svg")

# Ask the same of the weaker sites.
go_ORA_Down <- enrichGO(gene = sigDown_genes, universe = background_set, keyType = "ENTREZID", OrgDb = org.Mm.eg.db,
                        ont = "ALL", pAdjustMethod = "BH", qvalueCutoff = 0.05, readable = TRUE)
cat(sprintf("weaker: %d genes, %d terms at 0.05\n", n_distinct(sigDown_genes), nrow(data.frame(go_ORA_Down))))
go_ORA_Down <- enrichGO(gene = sigDown_genes, universe = background_set, keyType = "ENTREZID", OrgDb = org.Mm.eg.db,
                        ont = "ALL", pAdjustMethod = "BH", pvalueCutoff = 0.1, readable = TRUE)
go_ORA_Down_df <- data.frame(go_ORA_Down)
save(go_ORA_Down_df[, keep], "weaker.csv")
cat(sprintf("weaker: %d terms at 0.1\n", nrow(go_ORA_Down_df)))
print(head(go_ORA_Down_df[, c("ONTOLOGY", "Description", "GeneRatio", "BgRatio", "p.adjust")], 10), row.names = FALSE)
draw("dotplot_down.svg", dotplot(go_ORA_Down), 7, 6)
links <- rbind(data.frame(side = "up", links), data.frame(side = "down", network(go_ORA_Down, "network_down.svg")))
save(data.frame(pair = paste(links$side, links$pair), weight = links$weight), "links.csv")

# Ask what sites drawn by chance would find.
# This step is ours, not the course's. A gene with many sites is hit more easily. With n of all N sites drawn, a gene
# that has m of them is missed with the chance dhyper(0, m, N - m, n).
sites_of <- table(background_set)
by_chance <- function(result, changed, side) {
  N <- length(background_set); n <- length(changed)
  terms <- data.frame(result)
  bind_rows(lapply(seq_len(nrow(terms)), function(i) {
    r <- terms[i, ]
    hit <- sites_of[names(sites_of) %in% AnnotationDbi::get(r$ID, org.Mm.egGO2ALLEGS)]
    part <- function(x, k) as.numeric(strsplit(x, "/")[[1]][k])
    data.frame(term = paste(side, r$Description), found = r$Count,
               by_genes = part(r$GeneRatio, 2) * part(r$BgRatio, 1) / part(r$BgRatio, 2),
               by_sites = sum(1 - dhyper(0, hit, N - hit, n)), sites_per_gene = mean(hit),
               p_sites = phyper(sum(changed %in% names(hit)) - 1, sum(hit), N - sum(hit), n, lower.tail = FALSE))
  }))
}
chance <- rbind(by_chance(go_ORA_Up, sigUp_genes, "up"), by_chance(go_ORA_Down, sigDown_genes, "down"))
cat(sprintf("sites for each gene: %.1f\n", mean(sites_of)))
print(chance, row.names = FALSE, digits = 3)
save(chance, "chance.csv")
