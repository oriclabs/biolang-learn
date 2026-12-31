# The lesson in R, written by us: k-means, in base R and the package cluster, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(cluster))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# Numbers of clusters mean nothing, so the largest gets number 1.
cluster_of <- function(rows, k) {
  set.seed(42)
  found <- kmeans(rows, k, nstart = 100, iter.max = 100)
  groups <- as.integer(factor(found$cluster, order(-found$size)))
  o <- order(-found$size)
  list(rows = data.frame(rows, cluster = factor(groups)), groups = groups, within = found$tot.withinss,
    centres = data.frame(cluster = 1:k, depth = found$centers[o, 1], length = found$centers[o, 2], size = found$size[o], within = found$withinss[o]))
}
colours <- scale_colour_manual(values = c("#2a78d6", "#1baf7a", "#eda100", "#e34948", "#4a3aa7", "#7a7a7a"))
axes <- labs(x = "depth, standardised", y = "length, standardised")
show <- function(found, file) draw(ggplot(found$rows, aes(depth, length)) + geom_point(aes(colour = cluster), alpha = 0.7) + geom_point(data = found$centres, size = 6, shape = 8) + colours + axes, file, 5.4, 3.8)
standard <- function(rows) setNames(data.frame(scale(rows)), c("depth", "length"))
# How many animals of each species are in each cluster?
compare <- function(found, species) {
  t <- table(factor(species, unique(species)), found$groups)
  data.frame(species = rownames(t), setNames(data.frame(unclass(t)), paste0("cluster_", colnames(t))))
}
summed <- function(tries, rows) data.frame(k = 1:6, within = sapply(tries, function(t) t$within), explained = 100 * (1 - sapply(tries, function(t) t$within) / tries[[1]]$within),
  silhouette = c(NA, sapply(tries[-1], function(t) mean(silhouette(t$groups, dist(rows))[, 3]))))
elbow <- function(lines, file) draw(ggplot(lines, aes(k, within)) + geom_line() + geom_point() + labs(x = "number of clusters", y = "sum of squares within clusters"), file)

# Look at the penguins
penguins <- read.csv("data/penguins.csv", fileEncoding = "UTF-8-BOM")
penguins <- penguins[complete.cases(penguins[c("bill_depth_mm", "bill_length_mm")]), ]
draw(ggplot(penguins, aes(bill_depth_mm, bill_length_mm, colour = species)) + geom_point() + labs(x = "bill depth (mm)", y = "bill length (mm)"), "species.svg", 5.4, 3.8)

# Make three clusters
bills <- standard(penguins[c("bill_depth_mm", "bill_length_mm")])
three <- cluster_of(bills, 3)
write.csv(three$centres, "clusters.csv", row.names = FALSE)
show(three, "clusters.svg")

# Did the clusters find the species?
write.csv(compare(three, penguins$species), "species.csv", row.names = FALSE)

# How many clusters are there?
tries <- lapply(1:6, cluster_of, rows = bills)
lines <- summed(tries, bills)
write.csv(lines, "numbers.csv", row.names = FALSE)
joined <- function(part) do.call(rbind, lapply(1:6, function(k) data.frame(tries[[k]][[part]][c("depth", "length", "cluster")], k = paste("k =", k))))
draw(ggplot(joined("rows"), aes(depth, length)) + geom_point(aes(colour = cluster), alpha = 0.7) + geom_point(data = joined("centres")[c("depth", "length", "k")], size = 5, shape = 8) + facet_wrap(~k) + colours + axes, "tries.svg", 7.6, 4.8)
elbow(lines, "elbow.svg")

# Two clusters of finches
finches <- read.csv("data/finch_beaks.csv", fileEncoding = "UTF-8-BOM")
draw(ggplot(finches, aes(beak_depth_mm, beak_length_mm, colour = species)) + geom_point() + labs(x = "beak depth (mm)", y = "beak length (mm)"), "finches.svg", 5.4, 3.8)
beaks <- standard(finches[c("beak_depth_mm", "beak_length_mm")])
two <- cluster_of(beaks, 2)
write.csv(two$centres, "finch-clusters.csv", row.names = FALSE)
show(two, "finch-clusters.svg")

# Did it work this time?
write.csv(compare(two, finches$species), "finch-species.csv", row.names = FALSE)
finch_lines <- summed(lapply(1:6, cluster_of, rows = beaks), beaks)
write.csv(finch_lines, "finch-numbers.csv", row.names = FALSE)
elbow(finch_lines, "finch-elbow.svg")
