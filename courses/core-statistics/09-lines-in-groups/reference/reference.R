# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)
library(patchwork)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# The four pictures that tell whether a model may be trusted, as ggResidpanel's resid_panel() arranges them.
diagnose <- function(model, smooth, file) {
  d <- data.frame(fitted = fitted(model), residual = resid(model), root = sqrt(abs(rstandard(model))), cook = cooks.distance(model), n = seq_along(resid(model)))
  trend <- function(y) if (smooth) geom_line(aes(x, y), as.data.frame(lowess(d$fitted, y)), colour = "red", inherit.aes = FALSE)
  draw(
    ggplot(d, aes(fitted, residual)) + geom_point() + geom_hline(yintercept = 0, colour = "blue") + trend(d$residual) +
      labs(title = "Residual plot", x = "predicted values", y = "residuals") +
    ggplot(d, aes(sample = residual)) + stat_qq() + stat_qq_line(colour = "blue") +
      labs(title = "Q-Q plot", x = "theoretical quantiles", y = "sample quantiles") +
    ggplot(d, aes(fitted, root)) + geom_point() + trend(d$root) +
      labs(title = "Location-scale plot", x = "predicted values", y = "root of |standardized residuals|") +
    ggplot(d, aes(n, cook)) + geom_segment(aes(xend = n, yend = 0)) + geom_point() +
      labs(title = "Cook's distance", x = "observation", y = "Cook's distance") + plot_layout(ncol = 2),
    file, 6.4, 5.2)
}
steps <- function(what, model) {
  a <- anova(model)
  data.frame(term = paste0(what, ": ", rownames(a)), df = a$Df, sum_sq = a$`Sum Sq`, mean_sq = a$`Mean Sq`, f_value = a$`F value`, p_value = a$`Pr(>F)`)
}
of_model <- function(what, m) {
  s <- summary(m)$coefficients
  data.frame(term = paste0(what, ": ", rownames(s)), estimate = s[, 1], error = s[, 2], t = s[, 3], p = s[, 4])
}
dark <- c("#1B9E77", "#D95F02", "#7570B3")
# The dots of each group, with the fitted values of a model as lines.
lines_of <- function(rows, x, y, by, model, file) {
  rows$fitted <- fitted(model)
  draw(ggplot(rows, aes(.data[[x]], .data[[y]], colour = .data[[by]])) + geom_point() + geom_line(aes(y = fitted)) + scale_colour_manual(values = dark) + labs(x = x, y = y, colour = by), file)
}

# How dark is it under the trees?
trees <- read.csv("data/CS4-treelight.csv")
draw(ggplot(trees, aes(x = depth, y = light, colour = species)) + geom_point() + scale_colour_manual(values = dark) + labs(x = "Depth (m)", y = "Light intensity (lux)"), "trees.svg")
crossed <- lm(light ~ depth * species, data = trees)
lines_of(trees, "depth", "light", "species", crossed, "trees_lines.svg")

# Do the slopes differ?
print(anova(crossed))
print(summary(crossed))

# Which two lines describe the trees?
print(coef(lm(light ~ depth, data = trees, subset = species == "Conifer")))
added <- lm(light ~ depth + species, data = trees)
print(summary(added))
trees$fitted <- fitted(added)
trees$residual <- resid(added)
write.csv(head(trees[c("id", "species", "light", "fitted", "residual")], 10), "fitted.csv", row.names = FALSE)
lines_of(trees, "depth", "light", "species", added, "trees_parallel.svg")

# May the model be trusted?
diagnose(added, TRUE, "trees_diagnostics.svg")

# Does yarrow drive out clover?
clover <- read.csv("data/CS4-clover.csv")
yields <- lm(yield ~ yarrow * farm, data = clover)
lines_of(clover, "yarrow", "yield", "farm", yields, "clover_lines.svg")
diagnose(yields, TRUE, "clover_diagnostics.svg")
log_yields <- lm(log(yield) ~ yarrow * farm, data = clover)
diagnose(log_yields, TRUE, "clover_log_diagnostics.svg")
write.csv(rbind(steps("light", crossed), steps("clover", yields), steps("clover, log", log_yields)), "anova.csv", row.names = FALSE, na = "")
write.csv(rbind(of_model("light, crossed", crossed), of_model("light, added", added)), "coefficients.csv", row.names = FALSE)
print(anova(yields))
print(anova(log_yields))

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
