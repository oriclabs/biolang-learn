# The lesson in R, written by us: R's kmeans and the package cluster, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(SummarizedExperiment))
library(cluster)
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Which cells are alike?
study <- readRDS("data/scrnaseq.rds")
# The class of the object belongs to a package that is not needed for this: its parts are read by name.
counts <- attr(attr(study, "assays"), "data")$logcounts
print(dim(counts))
spread <- apply(counts, 1, var)
lively <- order(-spread)[1:500]
places <- prcomp(t(as.matrix(counts[lively, ])), rank. = 2)$x
places <- as.data.frame(sweep(places, 2, sign(places[1, ]), "*"))
by_size <- function(groups) as.integer(factor(groups, names(sort(-table(groups)))))
set.seed(1)
cluster <- function(k) by_size(kmeans(places, k, nstart = 30, iter.max = 100)$cluster)
colours <- c("#2a78d6", "#1baf7a", "#eda100", "#e34948", "#4a3aa7")
show <- function(groups, file) draw(ggplot(data.frame(places, cluster = factor(groups)), aes(PC1, PC2, colour = cluster)) + geom_point() + scale_colour_manual(values = colours), file, 5.6, 4)
four <- cluster(4)
show(four, "four.png")

# What if we ask for five groups?
five <- cluster(5)
show(five, "five.png")
sizes <- data.frame(cluster = c(paste(1:4, "of 4"), paste(1:5, "of 5")), cells = c(table(four), table(five)))
print(sizes, row.names = FALSE)
write.csv(sizes, "sizes.csv", row.names = FALSE)

# Does each cell lie well in its group?
apart <- dist(places)
width <- function(groups) silhouette(groups, apart)[, "sil_width"]
print(c(mean(width(four)), mean(width(five))), digits = 7)
ranked <- function(groups, title) {
  w <- width(groups)
  o <- order(groups, -w)
  data.frame(cell = seq_along(w), width = w[o], cluster = factor(groups[o]), groups = title)
}
widths <- rbind(ranked(four, "four groups"), ranked(five, "five groups"))
widths$groups <- factor(widths$groups, c("four groups", "five groups"))
draw(ggplot(widths, aes(cell, width, fill = cluster)) + geom_area(position = "identity") + facet_wrap(~groups) + scale_fill_manual(values = colours) + labs(x = "cells, by group", y = "silhouette width"), "widths.svg", 7.6, 3.4)
mean_widths <- data.frame(cluster = sizes$cluster, width = c(tapply(width(four), four, mean), tapply(width(five), five, mean)))
print(mean_widths, row.names = FALSE)
write.csv(mean_widths, "widths.csv", row.names = FALSE)

# Which number of groups is best?
numbers <- do.call(rbind, lapply(2:7, function(k) {
  fit <- kmeans(places, k, nstart = 100, iter.max = 100)
  data.frame(groups = k, within = fit$tot.withinss, width = mean(width(fit$cluster)))
}))
print(numbers, row.names = FALSE)
write.csv(numbers, "numbers.csv", row.names = FALSE)
long <- rbind(data.frame(groups = numbers$groups, value = numbers$width, what = "mean silhouette width"), data.frame(groups = numbers$groups, value = numbers$within, what = "sum of squares within groups"))
draw(ggplot(long, aes(groups, value)) + geom_line() + geom_point() + facet_wrap(~what, scales = "free_y") + labs(y = NULL), "numbers.svg", 8, 3.4)

# Would other cells give the same groups?
together <- function(k, groups) {
  same <- replicate(50, {
    centres <- kmeans(places[sample(nrow(places), replace = TRUE), ], k, nstart = 10, iter.max = 100)$centers
    anew <- max.col(-sapply(seq_len(k), function(i) (places$PC1 - centres[i, 1])^2 + (places$PC2 - centres[i, 2])^2))
    tapply(anew, groups, function(own) { n <- table(own); sum(n * (n - 1)) / (length(own) * (length(own) - 1)) })
  })
  data.frame(cluster = paste(seq_len(k), "of", k), together = rowMeans(same))
}
stable <- rbind(together(4, four), together(5, five))
print(stable, row.names = FALSE)
write.csv(stable, "stable.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
