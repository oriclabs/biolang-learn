# The lesson in R, written by us: principal components, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The sign of a component means nothing. Here the largest loading of each is above zero.
components <- function(rows) {
  found <- prcomp(rows, scale. = TRUE)
  sign <- ifelse(apply(found$rotation, 2, max) >= -apply(found$rotation, 2, min), 1, -1)
  list(percent = 100 * found$sdev^2 / sum(found$sdev^2), sd = found$sdev, loadings = sweep(found$rotation, 2, sign, "*"), scores = sweep(found$x, 2, sign, "*"))
}
write_loadings <- function(found, file) write.csv(data.frame(variable = rownames(found$loadings), found$loadings), file, row.names = FALSE)
scree <- function(found, file) {
  t <- data.frame(component = seq_along(found$percent), percent = found$percent)
  draw(ggplot(t, aes(component, percent)) + geom_line() + geom_point() + labs(y = "variance explained (%)"), file)
}
# Points are animals, arrows are measurements. The arrows are three times as long as the loadings, to be seen at all.
biplot_of <- function(found, group, file) {
  arrows <- data.frame(name = rownames(found$loadings), 3 * found$loadings)
  draw(ggplot(data.frame(found$scores, group), aes(PC1, PC2)) + geom_point(aes(colour = group), alpha = 0.6) +
    geom_segment(data = arrows, aes(xend = PC1, yend = PC2), x = 0, y = 0, arrow = arrow(length = unit(2, "mm"))) + geom_text(data = arrows, aes(label = name)), file, 6.2, 4.2)
}
bars <- function(found, file) {
  t <- data.frame(variable = rep(rownames(found$loadings), ncol(found$loadings)), component = rep(colnames(found$loadings), each = nrow(found$loadings)), value = c(found$loadings))
  draw(ggplot(t, aes(abs(value), factor(variable, rev(rownames(found$loadings))), fill = ifelse(value < 0, "negative", "positive"))) + geom_col() + facet_wrap(~component, ncol = 2) +
    labs(x = "size of the loading", y = NULL, fill = "sign"), file, 6.4, 4.8)
}
# The part of a component that lies between the groups: 1 means the groups explain it fully.
between <- function(values, group) sum(tapply(values, group, function(v) length(v) * (mean(v) - mean(values))^2)) / sum((values - mean(values))^2)

# Look at the measurements
finches <- read.csv("data/finches_hybridisation.csv")
measures <- c("weight", "wing", "tarsus", "blength", "bdepth", "bwidth")
draw(ggplot(finches, aes(blength, weight, colour = category)) + geom_point() + labs(x = "beak length (mm)", y = "weight (g)"), "beaks.svg")
draw(ggplot(finches, aes(category, weight)) + geom_boxplot() + labs(x = NULL, y = "weight (g)"), "weights.svg")
write.csv(data.frame(category = sort(unique(finches$category)), birds = c(table(finches$category)), aggregate(finches[measures], finches["category"], mean)[measures]), "means.csv", row.names = FALSE)

# Find the components
birds <- components(finches[measures])
write.csv(data.frame(component = paste0("PC", 1:6), sd = birds$sd, percent = birds$percent), "variance.csv", row.names = FALSE)
scree(birds, "scree.svg")

# What is each component made of?
write_loadings(birds, "loadings.csv")
biplot_of(birds, finches$category, "biplot.svg")
bars(birds, "bars.svg")

# Which component separates the species?
write.csv(data.frame(component = paste0("PC", 1:6), between = 100 * apply(birds$scores, 2, between, finches$category)), "between.csv", row.names = FALSE)

# Do the same for penguins
sizes <- c("bill_length_mm", "bill_depth_mm", "flipper_length_mm", "body_mass_g")
penguins <- read.csv("data/penguins.csv", fileEncoding = "UTF-8-BOM")
penguins <- penguins[complete.cases(penguins[sizes]), ]
cold <- components(penguins[sizes])
write.csv(data.frame(component = paste0("PC", 1:4), percent = cold$percent, between = 100 * apply(cold$scores, 2, between, penguins$species)), "penguins.csv", row.names = FALSE)
write_loadings(cold, "penguin-loadings.csv")
svg("penguin-pairs.svg", 7.6, 4.6)
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 3)))
two <- combn(sizes, 2)
for (i in 1:6) print(ggplot(penguins, aes(.data[[two[1, i]]], .data[[two[2, i]]])) + geom_point(alpha = 0.5) + labs(x = two[1, i], y = two[2, i]), vp = grid::viewport(layout.pos.row = (i + 2) %/% 3, layout.pos.col = (i - 1) %% 3 + 1))
invisible(dev.off())
scree(cold, "penguin-scree.svg")
biplot_of(cold, penguins$species, "penguin-biplot.svg")
bars(cold, "penguin-bars.svg")
