# The lesson in R, written by us: R's hclust and the package cluster, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(SummarizedExperiment))
library(cluster)
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Which samples are alike?
study <- readRDS("data/methylation.rds")
sites <- assay(study)
samples <- as.data.frame(colData(study))
age <- samples$Age
by_sample <- t(sites)
apart <- dist(by_sample)
tree <- hclust(apart)
size <- integer(36)
for (i in 1:36) size[i] <- sum(ifelse(tree$merge[i, ] < 0, 1, size[pmax(tree$merge[i, ], 1)]))
joins <- data.frame(step = 1:36, height = tree$height, size)
print(tail(joins, 4))
write.csv(joins, "joins.csv", row.names = FALSE)
limbs <- function(tree) {
  place <- order(tree$order)
  at <- numeric(length(tree$height))
  do.call(rbind, lapply(seq_along(at), function(i) {
    k <- tree$merge[i, ]
    x <- ifelse(k < 0, place[abs(k)], at[abs(k)])
    y <- ifelse(k < 0, 0, tree$height[abs(k)])
    at[i] <<- mean(x)
    h <- tree$height[i]
    data.frame(x = c(x, x[1]), y = c(y, h), xend = c(x, x[2]), yend = h)
  }))
}
draw(ggplot(limbs(tree)) + geom_segment(aes(x, y, xend = xend, yend = yend)) + geom_hline(yintercept = 50, linetype = "dashed", colour = "#e34948") +
  geom_hline(yintercept = 45, linetype = "dashed", colour = "#2a78d6") + labs(x = "samples", y = "height"), "tree.svg", 6.4)

# Where do we cut?
members <- data.frame(sample = rownames(by_sample), four = cutree(tree, 4), five = cutree(tree, 5), nine = cutree(tree, 9))
print(table(members$four))
print(table(members$five))
write.csv(members, "members.csv", row.names = FALSE)
colours <- c("#2a78d6", "#1baf7a", "#eda100", "#e34948")
draw(ggplot(data.frame(by_sample[, c("cg01644850", "cg01656216")], cluster = factor(members$four)), aes(cg01644850, cg01656216, colour = cluster)) + geom_point() + scale_colour_manual(values = colours), "two-sites.svg", 5.6, 4)

# What are the groups?
# The kind of cell in each sample, from the record of the data at GEO, GSE110554.
kinds <- strsplit("Neu NK Neu Bcell NK NK CD4T Bcell Neu CD8T CD8T Mono CD4T CD4T Mono CD8T Neu Mono CD8T Mono CD8T Bcell Mono CD8T CD4T Bcell CD4T Neu Bcell NK Mono NK Bcell CD4T Neu CD4T NK", " ")[[1]]
who <- do.call(rbind, lapply(sort(unique(kinds)), function(k) data.frame(kind = paste0(k, ", ", 4:5, " groups"), samples = sum(kinds == k),
  groups = sapply(4:5, function(n) paste(sort(unique(cutree(tree, n)[kinds == k])), collapse = " and ")))))
print(who, row.names = FALSE)
write.csv(who, "who.csv", row.names = FALSE)

# Does it matter how groups are joined?
shapes <- readRDS("data/cres.rds")
ways <- c("complete", "single", "ward.D", "ward.D2", "average", "mcquitty", "median", "centroid")
panels <- lapply(ways, function(way) hclust(dist(shapes), way))
dots <- do.call(rbind, Map(function(way, t) data.frame(x = shapes[, 1], y = shapes[, 2], way = way, cluster = factor(cutree(t, 2))), ways, panels))
dots$way <- factor(dots$way, ways)
draw(ggplot(dots, aes(x, y, colour = cluster)) + geom_point(size = 0.8) + facet_wrap(~way, ncol = 4) + scale_colour_manual(values = c("#2a78d6", "#e34948")) + labs(x = NULL, y = NULL), "ways.png", 8.6, 4.6)
split <- do.call(rbind, Map(function(way, t) data.frame(way, first = sum(cutree(t, 2) == 1), second = sum(cutree(t, 2) == 2), top = max(tail(t$height, 1))), ways, panels))
print(split, row.names = FALSE)
write.csv(split, "ways.csv", row.names = FALSE)

# What does alike mean?
example <- data.frame(a = c(1.1626853, -0.5859245, 1.7854650, -1.3325937, -0.4465668, 0.5696061), b = c(-0.02013537, -0.15038222, -0.62812676, 1.32322085, -1.52135057, -0.43742787), c = c(6.162685, 4.414076, 6.785465, 3.667406, 4.553433, 5.569606))
near <- function(how, d) {
  t <- hclust(d)
  data.frame(distance = how, joined_first = paste(sort(names(example)[-t$merge[1, ]]), collapse = " and "), height = t$height[1], last = t$height[2])
}
alike <- rbind(near("euclidean", dist(t(example))), near("pearson", as.dist(1 - cor(example))))
print(alike, row.names = FALSE)
write.csv(alike, "alike.csv", row.names = FALSE)
lines <- data.frame(feature = rep(1:6, 3), value = unlist(example), sample = rep(names(example), each = 6))
draw(ggplot(lines, aes(feature, value, colour = sample)) + geom_line() + scale_colour_manual(values = c("#e34948", "#2a78d6", "#1baf7a")), "samples.svg", 5.6)

# How good is a cut?
d <- as.matrix(apart)
dunn <- function(groups) { same <- outer(groups, groups, "=="); min(d[!same]) / max(d[same]) }
quality <- data.frame(groups = 2:10, dunn = sapply(2:10, function(k) dunn(cutree(tree, k))), width = sapply(2:10, function(k) mean(silhouette(cutree(tree, k), apart)[, 3])))
print(quality, row.names = FALSE)
write.csv(quality, "quality.csv", row.names = FALSE)
draw(ggplot(quality, aes(groups, dunn)) + geom_line() + geom_point() + labs(y = "Dunn index"), "dunn.svg")
heights <- data.frame(height = 10:70)
heights$n <- sapply(heights$height, function(h) max(cutree(tree, h = h)))
heights <- heights[heights$n > 1 & heights$n < 37, ]
heights$dunn <- sapply(heights$height, function(h) dunn(cutree(tree, h = h)))
draw(ggplot(heights, aes(height, dunn)) + geom_line() + geom_point() + labs(y = "Dunn index"), "dunn-heights.svg")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
