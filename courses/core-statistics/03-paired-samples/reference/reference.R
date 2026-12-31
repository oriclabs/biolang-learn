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
qq <- function(values, file) {
  draw(ggplot(data.frame(x = values), aes(sample = x)) + stat_qq() + stat_qq_line(colour = "blue") +
    labs(x = "theoretical quantiles", y = "sample quantiles"), file)
}
box <- function(values, label, file) draw(ggplot(data.frame(y = values), aes(x = "", y = y)) + geom_boxplot() + labs(x = "", y = label), file, 3)

# How does cortisol change over the day?
cortisol <- read.csv("data/CS1-twopaired.csv")
draw(ggplot(cortisol, aes(x = time, y = cortisol)) + geom_boxplot() + geom_jitter(width = 0.05) + ylab("Cortisol level (nmol/l)"), "cortisol_box.svg")

# What changes in each woman?
morning <- cortisol$cortisol[cortisol$time == "morning"]
evening <- cortisol$cortisol[cortisol$time == "evening"]
change <- evening - morning
box(change, "Change in cortisol (nmol/l)", "change_box.svg")
draw(ggplot(cortisol, aes(x = time, y = cortisol, group = patient_id)) + geom_point() + geom_line(), "pairs.svg")

# Does the mean change?
paired <- t.test(evening, morning, paired = TRUE)
print(paired)

# May the test be used here?
qq(change, "change_qq.svg")
print(shapiro.test(change))

# What do the ranks say?
ranks <- wilcox.test(evening, morning, paired = TRUE)
print(ranks)

# Are the front and hind legs of deer equally long?
deer <- read.csv("data/CS1-deer.csv")
hind <- deer$length[deer$leg == "hindleg"]
fore <- deer$length[deer$leg == "foreleg"]
extra <- hind - fore
draw(ggplot(deer, aes(x = leg, y = length)) + geom_boxplot(), "deer_box.svg")
box(extra, "leg_diff", "deer_change.svg")
draw(ggplot(deer, aes(x = leg, y = length, group = id)) + geom_point() + geom_line(), "deer_pairs.svg")
qq(extra, "deer_qq.svg")
# If the legs did not differ, each difference could as well have the other sign: 2^10 ways, all of them tried.
ways <- as.matrix(expand.grid(rep(list(c(1, -1)), 10)))
as_far <- sum(abs(ways %*% extra) >= abs(sum(extra)))
summaries <- rbind(describe("cortisol, morning", morning), describe("cortisol, evening", evening), describe("its change", change),
  describe("hind leg (cm)", hind), describe("foreleg (cm)", fore), describe("their difference", extra))
write.csv(summaries, "summary.csv", row.names = FALSE)
print(summaries)
tests <- rbind(row("cortisol: paired t-test", paired), row("cortisol: Welch's t-test, pairs ignored", t.test(evening, morning)),
  row("cortisol: Shapiro-Wilk of the changes", shapiro.test(change)), row("cortisol: Wilcoxon signed rank", ranks),
  row("deer: Shapiro-Wilk of the differences", shapiro.test(extra)),
  row("deer: Wilcoxon signed rank", suppressWarnings(wilcox.test(hind, fore, paired = TRUE))),
  row("deer: paired t-test", t.test(hind, fore, paired = TRUE)),
  row("deer: permutation test", list(statistic = mean(extra), p.value = as_far / 1024)))
write.csv(tests, "tests.csv", row.names = FALSE)
print(tests)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
