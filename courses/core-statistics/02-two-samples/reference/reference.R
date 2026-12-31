# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8) {
  svg(file, width = width, height = 3.4)
  print(plot)
  invisible(dev.off())
}
describe <- function(what, v) data.frame(what = what, n = length(v), mean = mean(v), sd = sd(v), min = min(v), median = median(v), max = max(v))
row <- function(test, result) data.frame(test = test, statistic = unname(result$statistic), p = result$p.value)
# Levene's test around the median: an analysis of variance of the distances from it.
levene <- function(values, groups) {
  a <- anova(lm(abs(values - ave(values, groups, FUN = median)) ~ factor(groups)))
  list(statistic = a[1, "F value"], p.value = a[1, "Pr(>F)"])
}
qq <- function(rows, value, group, file) {
  draw(ggplot(rows, aes(sample = .data[[value]])) + stat_qq() + stat_qq_line(colour = "blue") + facet_wrap(vars(.data[[group]])) +
    labs(x = "theoretical quantiles", y = "sample quantiles"), file, 6)
}

# How long are the fish in the two rivers?
rivers <- read.csv("data/CS1-twosample.csv")
turtles <- read.csv("data/CS1-turtle.csv")
aripo <- rivers$length[rivers$river == "Aripo"]
guanapo <- rivers$length[rivers$river == "Guanapo"]
females <- turtles$serum[turtles$sex == "Female"]
males <- turtles$serum[turtles$sex == "Male"]
summaries <- rbind(describe("Aripo (mm)", aripo), describe("Guanapo (mm)", guanapo), describe("female turtles", females), describe("male turtles", males))
write.csv(summaries, "summary.csv", row.names = FALSE)
print(summaries)
draw(ggplot(rivers, aes(x = river, y = length)) + geom_boxplot(), "rivers_box.svg")

# Is each group normal?
qq(rivers, "length", "river", "rivers_qq.svg")

# Do the two groups spread equally?
bartlett <- bartlett.test(length ~ river, data = rivers)
print(bartlett)

# Do the means differ?
student <- t.test(length ~ river, data = rivers, var.equal = TRUE)
print(student)

# And without a normal shape?
ranks <- suppressWarnings(wilcox.test(length ~ river, data = rivers))
print(ranks)

# Do male and female turtles differ?
draw(ggplot(turtles, aes(x = sex, y = serum)) + geom_boxplot(), "turtles_box.svg")
qq(turtles, "serum", "sex", "turtles_qq.svg")
tests <- rbind(
  row("rivers: Shapiro-Wilk, Aripo", shapiro.test(aripo)), row("rivers: Shapiro-Wilk, Guanapo", shapiro.test(guanapo)),
  row("rivers: Bartlett", bartlett), row("rivers: Levene", levene(rivers$length, rivers$river)),
  row("rivers: Student's t-test", student), row("rivers: Welch's t-test", t.test(length ~ river, data = rivers)), row("rivers: Mann-Whitney", ranks),
  row("turtles: Shapiro-Wilk, female", shapiro.test(females)), row("turtles: Shapiro-Wilk, male", shapiro.test(males)),
  row("turtles: Bartlett", bartlett.test(serum ~ sex, data = turtles)), row("turtles: Levene", levene(turtles$serum, turtles$sex)),
  row("turtles: Student's t-test", t.test(serum ~ sex, data = turtles, var.equal = TRUE)), row("turtles: Mann-Whitney", wilcox.test(serum ~ sex, data = turtles))
)
write.csv(tests, "tests.csv", row.names = FALSE)
print(tests)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
