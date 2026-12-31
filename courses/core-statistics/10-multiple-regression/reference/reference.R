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

# What moves with the dust in London's air?
air <- read.csv("data/CS5-pm2_5.csv")
draw(ggplot(air, aes(x = location, y = pm2_5)) + geom_boxplot() + geom_jitter(width = 0.1, alpha = 0.3), "air_box.svg")
draw(ggplot(air, aes(x = wind_m_s, y = pm2_5, colour = location)) + geom_point() + scale_colour_manual(values = dark), "air_wind.svg")
print(cor(air[c("avg_temp", "pm2_5", "rain_mm", "wind_m_s")]))

# Which terms does the full model need?
full <- lm(pm2_5 ~ avg_temp + location + rain_mm + wind_m_s + wind_m_s:location, data = air)
print(summary(full))
print(anova(full))

# Without the rain
smaller <- lm(pm2_5 ~ avg_temp + location + wind_m_s + location:wind_m_s, data = air)
print(summary(smaller))
diagnose(smaller, TRUE, "air_diagnostics.svg")
lines_of(air, "wind_m_s", "pm2_5", "location", lm(pm2_5 ~ location * wind_m_s, data = air), "air_lines.svg")

# Which simple models are inside it?
added <- lm(pm2_5 ~ avg_temp + location + wind_m_s, data = air)
wind <- lm(pm2_5 ~ wind_m_s, data = air)
place <- lm(pm2_5 ~ location, data = air)
lines_of(air, "wind_m_s", "pm2_5", "location", lm(pm2_5 ~ location + wind_m_s, data = air), "air_parallel.svg")
print(tapply(air$pm2_5, air$location, mean))
print(coef(lm(pm2_5 ~ 1, data = air)))

# How much wood is in a tree?
trees <- read.csv("data/CS5-Trees.csv")
draw(ggplot(trees, aes(x = girth, y = volume)) + geom_point(), "trees_girth.svg")
draw(ggplot(trees, aes(x = height, y = volume)) + geom_point(), "trees_height.svg")
wood <- lm(volume ~ height * girth, data = trees)
wood_added <- lm(volume ~ height + girth, data = trees)
diagnose(wood, TRUE, "trees_diagnostics.svg")
diagnose(wood_added, TRUE, "trees_added_diagnostics.svg")
coefficients <- rbind(of_model("full", full), of_model("without rain", smaller), of_model("added", added), of_model("wind alone", wind), of_model("location alone", place),
  of_model("trees, full", wood), of_model("trees, added", wood_added), of_model("trees, height", lm(volume ~ height, data = trees)), of_model("trees, girth", lm(volume ~ girth, data = trees)))
write.csv(coefficients, "coefficients.csv", row.names = FALSE)
write.csv(rbind(steps("full", full), steps("trees", wood)), "anova.csv", row.names = FALSE, na = "")
print(coefficients)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
