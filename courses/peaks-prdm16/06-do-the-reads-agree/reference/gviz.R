# The course clicks through IGV (lesson 06). Here rtracklayer reads the same files, and Gviz and ggplot2 draw the views.
suppressPackageStartupMessages({ library(rtracklayer); library(Gviz); library(ggplot2) })
options(ucscChromosomeNames = FALSE)
save <- function(table, file) write.csv(table, file, row.names = FALSE, quote = FALSE)

# Open the tracks.
files <- c("WT_H3K27ac_ChIPseq_REP3", "WT_H3K27ac_input_REP3", "cKO_H3K27ac_ChIPseq_REP3", "cKO_H3K27ac_input_REP3")
names <- c("WT ChIP Rep_3", "WT Input Rep_3", "cKO ChIP Rep_3", "cKO Input Rep_3")
bigwig <- lapply(files, function(f) BigWigFile(paste0("data/", f, ".bigWig")))
wt_sites <- import("data/WT_enriched.bed")
cko_sites <- import("data/cKO_enriched.bed")
cat(length(wt_sites), "sites stronger in WT,", length(cko_sites), "stronger in cKO\n")

# See what one read is worth.
whole <- lapply(bigwig, import, as = "Rle")
smallest <- sapply(whole, function(v) min(sapply(v, function(chrom) min(chrom[chrom > 0], Inf))))
area <- sapply(whole, function(v) sum(as.numeric(sapply(v, sum))))
depth <- data.frame(track = names, one_read = smallest, reads = round(1e6 / smallest), area = area)
save(depth, "depth.csv")
print(depth)

# Draw the whole genome.
main <- paste0("chr", c(1:19, "X", "Y"))
lengths <- seqlengths(seqinfo(bigwig[[1]]))[main]
bins <- tileGenome(lengths, tilewidth = 5e6, cut.last.tile.in.chrom = TRUE)
means <- sapply(whole, function(v) binnedAverage(bins, v[main], "mean")$mean)
genome <- data.frame(bin = sprintf("%s:%d", seqnames(bins), start(bins) - 1L), setNames(as.data.frame(means), c("wt_chip", "wt_input", "cko_chip", "cko_input")))
save(genome, "genome.csv")
before <- setNames(cumsum(c(0, as.numeric(lengths)))[seq_along(main)], main)
centre <- before[as.character(seqnames(bins))] + (start(bins) - 1 + end(bins)) / 2
drawn <- data.frame(position = rep(centre, 4) / 1e6, mean = as.vector(means), track = factor(rep(names, each = length(bins)), names))
figure <- ggplot(drawn, aes(position, mean)) + geom_segment(aes(xend = position, y = 0, yend = mean), colour = "#0000B2", linewidth = 0.4) +
  facet_grid(rows = vars(track)) + labs(x = "Position in the genome, chr1 to chr19, X and Y (Mb)", y = "Mean of 5 Mb") + theme_bw()
ggsave("genome.svg", figure, width = 8, height = 6, device = grDevices::svg)

# Go to one site.
view <- function(place) {
  region <- as(place, "GRanges")
  lapply(bigwig, function(b) import(b, which = region))
}
place <- "chr13:64399764-64402164"
signal <- view(place)
rows <- do.call(rbind, lapply(1:4, function(i) data.frame(interval = paste(names[i], start(signal[[i]]) - 1), end = end(signal[[i]]), value = signal[[i]]$score)))
save(rows, "intervals.csv")
draw <- function(file, place, signal, limits, titles, colours) {
  region <- as(place, "GRanges"); chrom <- as.character(seqnames(region))
  sites <- function(bed, name, colour) {
    found <- subsetByOverlaps(bed, region)
    if (length(found) == 0) return(AnnotationTrack(name = name))
    AnnotationTrack(found, name = name, fill = colour, col = colour)
  }
  tracks <- c(list(GenomeAxisTrack()),
    lapply(1:4, function(i) DataTrack(signal[[i]], name = titles[i], type = "histogram", fill.histogram = colours[i], col.histogram = colours[i], ylim = limits[[i]])),
    list(sites(wt_sites, "WT sites", "#0000B2"), sites(cko_sites, "cKO sites", colours[3])))
  svg(file, width = 8, height = 8)
  plotTracks(tracks, from = start(region), to = end(region), chromosome = chrom, sizes = c(1, 3, 3, 3, 3, 1.5, 1.5))
  dev.off()
}
highest <- function(signal) sapply(signal, function(s) max(s$score))
blue <- rep("#0000B2", 4)
own <- lapply(highest(signal), function(h) c(0, h))
draw("own_ranges.svg", place, signal, own, files, blue)

# Give the tracks one range.
draw("range_0_2.svg", place, signal, c(list(c(0, 2)), own[-1]), files, blue)
shared <- function(signal) rep(list(c(0, max(highest(signal)))), 4)
coloured <- c("#0000B2", "#0000B2", "#FF8C00", "#FF8C00")
draw("one_range.svg", place, signal, shared(signal), names, coloured)

# Judge three sites.
sites <- c("chr13:64400764-64401164", "chr1:131492210-131492610", "chr7:130677389-130677789")
views <- c("chr13:64398361-64403563", "chr1:131490297-131494519", "chr7:130674445-130680728")
ranges <- NULL; judged <- NULL
for (k in 1:3) {
  signal <- view(views[k])
  draw(c("site_chr13.svg", "site_chr1.svg", "site_chr7.svg")[k], views[k], signal, shared(signal), names, coloured)
  ranges <- rbind(ranges, data.frame(view = views[k], t(setNames(highest(signal), c("wt_chip", "wt_input", "cko_chip", "cko_input"))), shared = max(highest(signal))))
  site <- as(sites[k], "GRanges")
  mean_of <- function(v) mean(v[[as.character(seqnames(site))]][start(site):end(site)])
  judged <- rbind(judged, data.frame(site = sites[k], t(setNames(sapply(whole, mean_of), c("wt_chip", "wt_input", "cko_chip", "cko_input"))),
    wt_list = sum(overlapsAny(site, wt_sites)), cko_list = sum(overlapsAny(site, cko_sites))))
}
save(ranges, "ranges.csv")
save(judged, "sites.csv")
print(ranges); print(judged)
