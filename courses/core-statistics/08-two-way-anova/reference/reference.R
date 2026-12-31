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
  data.frame(term = paste0(what, ": ", gsub("factor\\(|\\)", "", rownames(a))), df = a$Df, sum_sq = a$`Sum Sq`, mean_sq = a$`Mean Sq`, f_value = a$`F value`, p_value = a$`Pr(>F)`)
}
dark <- c("#1B9E77", "#D95F02", "#7570B3")
# The mean of each combination, as dots joined by lines: one line for each level of `by`.
meet <- function(rows, x, y, by, file) draw(
  ggplot(rows, aes(x = factor(.data[[x]]), y = .data[[y]], colour = factor(.data[[by]]), group = .data[[by]])) +
    stat_summary(fun = mean, geom = "point", size = 3) + stat_summary(fun = mean, geom = "line") +
    scale_colour_manual(values = dark) + labs(x = x, y = y, colour = by), file)
boxes <- function(rows, x, y, file) draw(ggplot(rows, aes(.data[[x]], .data[[y]])) + geom_boxplot() + labs(x = x, y = y), file)

# Who gained weight?
exercise <- read.csv("data/CS4-exercise.csv")
boxes(exercise, "sex", "weight", "sex_box.svg")
boxes(exercise, "exercise", "weight", "exercise_box.svg")
draw(ggplot(exercise, aes(x = sex, y = weight, fill = exercise)) + geom_boxplot() + scale_fill_manual(values = dark), "both_box.svg")

# Do the lines run side by side?
meet(exercise, "sex", "weight", "exercise", "sex_lines.svg")
meet(exercise, "exercise", "weight", "sex", "exercise_lines.svg")

# May the model be trusted?
lm_exercise <- lm(weight ~ sex * exercise, data = exercise)
diagnose(lm_exercise, FALSE, "exercise_diagnostics.svg")

# What does the table say?
print(anova(lm_exercise))
print(anova(lm(weight ~ exercise * sex, data = exercise)))

# How do plants answer to auxin?
auxin <- read.csv("data/CS4-auxin.csv")
boxes(auxin, "genotype", "plant_height", "auxin_box.svg")
meet(auxin, "concentration", "plant_height", "genotype", "auxin_lines.svg")
lm_auxin <- lm(plant_height ~ concentration * genotype, data = auxin)
diagnose(lm_auxin, FALSE, "auxin_diagnostics.svg")
print(anova(lm_auxin))

# What do tulips need, water or light?
tulips <- read.csv("data/CS4-tulip.csv")
meet(tulips, "shade", "blooms", "water", "tulip_lines.svg")
lm_tulips <- lm(blooms ~ factor(water) * factor(shade), data = tulips)
diagnose(lm_tulips, FALSE, "tulip_diagnostics.svg")
write.csv(rbind(steps("exercise", lm_exercise), steps("auxin", lm_auxin), steps("tulips", lm_tulips)), "anova.csv", row.names = FALSE, na = "")
print(anova(lm_tulips))
means <- tapply(exercise$weight, exercise[c("sex", "exercise")], mean)
means <- data.frame(sex = rownames(means), control = means[, "control"], exercise = means[, colnames(means) != "control"])
means$loss <- means$control - means$exercise
write.csv(means, "means.csv", row.names = FALSE)
print(means)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
