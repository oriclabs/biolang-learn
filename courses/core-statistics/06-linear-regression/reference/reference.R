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
fitted_line <- function(rows, x, y, file) draw(ggplot(rows, aes(.data[[x]], .data[[y]])) + geom_point() + geom_smooth(method = "lm", formula = y ~ x, se = FALSE) + labs(x = x, y = y), file)
of_model <- function(m) {
  s <- summary(m)
  data.frame(model = deparse(formula(m)), intercept = coef(m)[[1]], slope = coef(m)[[2]], error = s$coefficients[2, 2], r_squared = s$r.squared, adjusted = s$adj.r.squared)
}

# Do assaults and murders go together?
arrests <- read.csv("data/CS3-usarrests.csv")
draw(ggplot(arrests, aes(x = assault, y = murder)) + geom_point(), "arrests.svg")

# Does a straight line fit?
model <- lm(murder ~ assault, data = arrests)
diagnose(model, TRUE, "arrests_diagnostics.svg")

# What is the line, and is its slope real?
print(summary(model))
print(anova(model))
print(predict(model, data.frame(assault = c(100, 200, 300)), interval = "prediction"))
fitted_line(arrests, "assault", "murder", "arrests_line.svg")

# Do people live shorter where murder is common?
states <- read.csv("data/CS3-statedata.csv")
fitted_line(states, "murder", "life_exp", "life_line.svg")
life <- lm(life_exp ~ murder, data = states)
diagnose(life, TRUE, "life_diagnostics.svg")
print(anova(life))

# Do cold states have more graduates?
fitted_line(states, "frost", "hs_grad", "frost_line.svg")
frost <- lm(hs_grad ~ frost, data = states)
diagnose(frost, TRUE, "frost_diagnostics.svg")
models <- rbind(of_model(model), of_model(life), of_model(frost))
write.csv(models, "models.csv", row.names = FALSE)
print(models)
write.csv(rbind(steps("arrests", model), steps("life expectancy", life), steps("graduates", frost)), "anova.csv", row.names = FALSE, na = "")
points <- data.frame(state = arrests$state, fitted = fitted(model), residual = resid(model), leverage = hatvalues(model), std_residual = rstandard(model), cook_distance = cooks.distance(model))
points <- head(points[order(-points$cook_distance), ], 5)
write.csv(points, "influence.csv", row.names = FALSE)
print(points)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
