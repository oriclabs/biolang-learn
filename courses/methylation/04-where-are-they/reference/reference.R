# The lesson in R, written by us: genes and islands around the sites that differ, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
read_calls <- function(name, least) {
  d <- read.delim(file.path("data", paste0(name, ".myCpG.txt")))
  d <- d[d$coverage >= least, ]
  d$cs <- floor(d$coverage * d$freqC / 100 + 0.5)
  d$ts <- floor(d$coverage * d$freqT / 100 + 0.5)
  d
}
names <- c("test1", "test2", "control1", "control2")
samples <- lapply(names, read_calls, least = 10)
key <- function(d) paste0(d$chrBase, d$strand)
keys <- Reduce(intersect, lapply(samples, key))
keys <- keys[order(as.numeric(sub("chr21\\.([0-9]+).", "\\1", keys)))]
cs <- sapply(samples, function(d) d$cs[match(keys, key(d))])
ts <- sapply(samples, function(d) d$ts[match(keys, key(d))])
base <- samples[[1]]$base[match(keys, key(samples[[1]]))]
group <- c(1, 1, 0, 0)
test_site <- function(cs, ts) {
  model <- suppressWarnings(glm(cbind(cs, ts) ~ group, family = binomial))
  chi2 <- max(model$null.deviance - model$deviance, 0)
  c(difference = 100 * (sum(cs[1:2]) / sum(cs[1:2] + ts[1:2]) - sum(cs[3:4]) / sum(cs[3:4] + ts[3:4])), chi2 = chi2, p = pchisq(chi2, 1, lower.tail = FALSE))
}
results <- data.frame(site = keys, base = base, t(sapply(seq_along(keys), function(i) test_site(cs[i, ], ts[i, ]))))
unchanged <- 0.592173
results$q <- p.adjust(results$p, "BH") * unchanged

# Take the sites that differ
hits <- results[results$q < 0.01 & abs(results$difference) > 25, ]
cat(nrow(hits), "sites\n")

# Which parts of genes are they in?
genes <- read.delim("data/refseq.hg18.bed.txt", header = FALSE)
genes <- genes[genes$V1 == "chr21", ]
whole <- function(text) as.numeric(strsplit(text, ",")[[1]])
exons <- lapply(seq_len(nrow(genes)), function(i) cbind(genes$V2[i] + whole(genes$V12[i]) + 1, genes$V2[i] + whole(genes$V12[i]) + whole(genes$V11[i])))
introns <- lapply(exons, function(e) cbind(head(e[, 2], -1) + 1, tail(e[, 1], -1) - 1))
start <- ifelse(genes$V6 == "+", genes$V2, genes$V3)
promoters <- cbind(start - 1000, start + 1000)
inside <- function(places, bases) sapply(bases, function(b) any(b >= places[, 1] & b <= places[, 2]))
promoter <- inside(promoters, hits$base)
exon <- inside(do.call(rbind, exons), hits$base)
intron <- inside(do.call(rbind, introns), hits$base)
neither <- !promoter & !exon & !intron
overlap <- data.frame(part = c("promoter", "exon", "intron", "neither"), any = 100 * c(mean(promoter), mean(exon), mean(intron), mean(neither)),
  first = 100 * c(mean(promoter), mean(exon & !promoter), mean(intron & !exon & !promoter), mean(neither)))
write.csv(overlap, "genes.csv", row.names = FALSE)
draw(ggplot(overlap, aes(factor(part, part), first)) + geom_col() + labs(x = NULL, y = "sites that differ (%)"), "genes.svg")

# How far is the next gene start?
# Both ends are counted, so a site on the start itself has distance 1.
near <- data.frame(site = hits$site, distance = sapply(hits$base, function(b) min(abs(b - start)) + 1))
write.csv(near, "nearest.csv", row.names = FALSE)
draw(ggplot(near, aes(log10(distance))) + geom_histogram(binwidth = 0.25) + labs(x = "log10 of the distance to a gene start", y = "sites that differ"), "distances.svg")

# Are they in CpG islands?
islands <- read.delim("data/cpgi.hg18.bed.txt", header = FALSE)
islands <- with(islands[islands$V1 == "chr21", ], cbind(V2 + 1, V3))
place <- function(bases) ifelse(inside(islands, bases), "island", ifelse(inside(islands + rep(c(-2000, 2000), each = nrow(islands)), bases), "shore", "elsewhere"))
places <- c("island", "shore", "elsewhere")
counted <- function(bases) 100 * c(table(factor(place(bases), places))) / length(bases)
t <- data.frame(place = places, differ = counted(hits$base), all = counted(results$base), more = counted(hits$base[hits$difference > 0]), less = counted(hits$base[hits$difference < 0]))
write.csv(t, "islands.csv", row.names = FALSE)
bars <- data.frame(place = factor(rep(places, 2), places), sites = rep(c("sites that differ", "all sites"), each = 3), percent = c(t$differ, t$all))
draw(ggplot(bars, aes(place, percent, fill = sites)) + geom_col(position = "dodge") + labs(x = NULL, y = "sites (%)"), "islands.svg")

# How methylated is each promoter?
one <- samples[[1]]
covered <- do.call(rbind, lapply(sort(unique(promoters[, 1])), function(a) {
  own <- one[one$base >= a & one$base <= a + 2000, ]
  data.frame(from = a, sites = nrow(own), reads = sum(own$coverage), cs = sum(own$cs), ts = sum(own$ts))
}))
write.csv(covered[covered$sites > 0, ], "promoters.csv", row.names = FALSE)
