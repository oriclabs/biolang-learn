# The lesson in R, written by us: the same sites in four samples, in base R, and plots of ggplot2.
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

# Which sites do all samples share?
samples <- lapply(names, read_calls, least = 10)
key <- function(d) paste0(d$chrBase, d$strand)
keys <- Reduce(intersect, lapply(samples, key))
keys <- keys[order(as.numeric(sub("chr21\\.([0-9]+).", "\\1", keys)))]
cs <- sapply(samples, function(d) d$cs[match(keys, key(d))])
ts <- sapply(samples, function(d) d$ts[match(keys, key(d))])
base <- samples[[1]]$base[match(keys, key(samples[[1]]))]
write.csv(data.frame(samples = c(names, "in all four"), sites = c(sapply(samples, nrow), length(keys))), "sites.csv", row.names = FALSE)

# How alike are the samples?
percent <- 100 * cs / (cs + ts)
colnames(percent) <- names
together <- cor(percent)
write.csv(data.frame(sample = names, together), "alike.csv", row.names = FALSE)
shares <- as.data.frame(percent)
pairs <- list(c("test1", "test2"), c("control1", "control2"), c("test1", "control1"), c("test2", "control2"))
svg("pairs.svg", 5.6, 5.2)
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
for (i in 1:4) {
  p <- pairs[[i]]
  print(ggplot(shares, aes(.data[[p[1]]], .data[[p[2]]])) + geom_point(alpha = 0.3) + labs(title = sprintf("r = %.3f", together[p[1], p[2]]), x = p[1], y = p[2]),
    vp = grid::viewport(layout.pos.row = (i + 1) %/% 2, layout.pos.col = 2 - i %% 2))
}
invisible(dev.off())

# Which samples belong together?
tree <- hclust(as.dist(1 - together), "ward.D")
size <- integer(3)
for (i in 1:3) size[i] <- sum(ifelse(tree$merge[i, ] < 0, 1, size[pmax(tree$merge[i, ], 1)]))
write.csv(data.frame(step = 1:3, height = tree$height, samples = size), "joins.csv", row.names = FALSE)

# What separates them?
found <- prcomp(percent, scale. = TRUE)
parts <- data.frame(component = 1:4, percent = 100 * found$sdev^2 / sum(found$sdev^2))
write.csv(parts, "components.csv", row.names = FALSE)
draw(ggplot(parts, aes(component, percent)) + geom_col() + labs(y = "differences explained (%)"), "components.svg")
places <- data.frame(second = found$rotation[, 2], third = found$rotation[, 3], group = c("test", "test", "control", "control"))
draw(ggplot(places, aes(second, third, colour = group)) + geom_point(size = 3) + labs(x = "component 2", y = "component 3"), "places.svg")

# Could a batch be behind it?
age <- c(19, 34, 23, 40)
write.csv(data.frame(component = 1:4, batch_p = apply(found$rotation, 2, function(w) wilcox.test(w[1:2], w[3:4])$p.value), age_p = apply(found$rotation, 2, function(w) cor.test(w, age)$p.value)), "linked.csv", row.names = FALSE)
