# How similar are the open regions of twenty fetal tissues?
suppressPackageStartupMessages(library(GenomicRanges))
read_bed <- function(name) {
  x <- read.table(file.path("data", paste0(name, ".bed")), sep = "\t")
  GRanges(x[[1]], IRanges(x[[2]] + 1, x[[3]]))
}
bases <- function(x) sum(as.numeric(width(x)))
similar <- function(a, b) {
  shared <- bases(suppressWarnings(intersect(a, b)))
  shared / (bases(a) + bases(b) - shared)
}

# How similar are two samples of the heart?
heart <- read_bed("fHeart-DS16621")
print(similar(heart, read_bed("fHeart-DS15839")))

# How similar are heart and skin?
print(similar(heart, read_bed("fSkin_fibro_bicep_R-DS19745")))

# How similar is every pair of the twenty samples?
names <- sub(".bed", "", sort(list.files("data", "^f.*bed$"), method = "radix"), fixed = TRUE)
samples <- setNames(lapply(names, read_bed), names)
x <- sapply(samples, function(b) sapply(samples, function(a) similar(a, b)))
print(x[1:5, 1:3])
write.csv(data.frame(sample = names, x, check.names = FALSE), "similarity.csv", row.names = FALSE, quote = FALSE)

# Do samples of the same tissue lie together?
library(ggplot2)
pca <- princomp(x)
labels <- sub("[-_].*", "", names)
# The sign of a component is arbitrary: here fHeart-DS16621 is positive.
scores <- sweep(pca$scores[, 1:2], 2, sign(pca$scores["fHeart-DS16621", 1:2]), "*")
write.csv(data.frame(sample = names, PC1 = scores[, 1], PC2 = scores[, 2]), "components.csv", row.names = FALSE, quote = FALSE)
print(round(pca$sdev[1:2]^2 / sum(pca$sdev^2), 4))
plot <- ggplot(data.frame(scores, tissue = labels), aes(Comp.1, Comp.2, colour = tissue)) + geom_point(size = 3)
ggsave("pca.png", plot, width = 7, height = 5, dpi = 100)

# Which tissues are alike?
suppressPackageStartupMessages(library(gplots))
png("heatmap.png", width = 900, height = 900)
heatmap.2(x, col = RColorBrewer::brewer.pal(9, "Blues"), margins = c(14, 14), density.info = "none", lhei = c(2, 8), trace = "none")
invisible(dev.off())
tree <- hclust(dist(x))
print(names[tree$order])
