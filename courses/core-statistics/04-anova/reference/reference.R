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
row <- function(test, result) data.frame(test = test, statistic = unname(result$statistic), p = result$p.value)
pairs_of <- function(what, model) {
  t <- TukeyHSD(aov(model))[[1]]
  data.frame(pair = paste0(what, ": ", sub("-", " - ", rownames(t))), difference = t[, "diff"], lower = t[, "lwr"], upper = t[, "upr"], p = t[, "p adj"])
}

# How fast do the birds feed on three kinds of shore?
birds <- read.csv("data/CS2-oystercatcher-feeding.csv")
summary <- do.call(rbind, lapply(split(birds, birds$site), function(g) data.frame(site = g$site[1], n = nrow(g), mean = mean(g$feeding), sd = sd(g$feeding), median = median(g$feeding))))
write.csv(summary, "summary.csv", row.names = FALSE)
print(summary)
draw(ggplot(birds, aes(x = site, y = feeding)) + geom_boxplot(), "birds_box.svg")

# Are the residuals normal?
lm_birds <- lm(feeding ~ site, data = birds)
print(shapiro.test(resid(lm_birds)))

# Do the groups spread equally?
print(bartlett.test(feeding ~ site, data = birds))

# What do four pictures say?
diagnose(lm_birds, FALSE, "birds_diagnostics.svg")

# Does the shore make a difference?
print(anova(lm_birds))

# Which groups differ?
made_up <- read.csv("data/CS2-tukey.csv")
draw(ggplot(made_up, aes(x = group, y = response)) + geom_boxplot(), "tukey_box.svg")
lm_made_up <- lm(response ~ group, data = made_up)
print(pairs_of("made-up data", lm_made_up))

# Does the food change a lobster's weight?
lobsters <- read.csv("data/CS2-lobsters.csv")
draw(ggplot(lobsters, aes(x = diet, y = weight)) + geom_boxplot(), "lobsters_box.svg")
lm_lobsters <- lm(weight ~ diet, data = lobsters)
diagnose(lm_lobsters, FALSE, "lobsters_diagnostics.svg")
write.csv(rbind(steps("birds", lm_birds), steps("made-up data", lm_made_up), steps("lobsters", lm_lobsters)), "anova.csv", row.names = FALSE, na = "")
print(anova(lm_lobsters))
write.csv(rbind(pairs_of("made-up data", lm_made_up), pairs_of("lobsters", lm_lobsters)), "pairs.csv", row.names = FALSE)
normal <- function(what, values, groups) do.call(rbind, lapply(split(values, groups), function(v) shapiro.test(v))) |> as.data.frame() |>
  (\(t) data.frame(test = paste0(what, ": Shapiro-Wilk, ", rownames(t)), statistic = unlist(t$statistic), p = unlist(t$p.value)))()
tests <- rbind(normal("birds", birds$feeding, birds$site), row("birds: Shapiro-Wilk, residuals", shapiro.test(resid(lm_birds))), row("birds: Bartlett", bartlett.test(feeding ~ site, data = birds)),
  normal("lobsters", lobsters$weight, lobsters$diet), row("lobsters: Shapiro-Wilk, residuals", shapiro.test(resid(lm_lobsters))), row("lobsters: Bartlett", bartlett.test(weight ~ diet, data = lobsters)))
write.csv(tests, "checks.csv", row.names = FALSE)
print(tests)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
