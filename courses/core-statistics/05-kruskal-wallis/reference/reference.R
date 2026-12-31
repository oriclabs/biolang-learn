# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
row <- function(test, result) data.frame(test = test, statistic = unname(result$statistic), p = result$p.value)
# Levene's test around the median: an analysis of variance of the distances from it.
levene <- function(values, groups) {
  a <- anova(lm(abs(values - ave(values, groups, FUN = median)) ~ factor(groups)))
  list(statistic = a[1, "F value"], p.value = a[1, "Pr(>F)"])
}

# How rough are monkeys to those they know?
monkeys <- read.csv("data/CS2-spidermonkey.csv")
summary <- do.call(rbind, lapply(split(monkeys, monkeys$familiarity), function(g) data.frame(familiarity = g$familiarity[1], n = nrow(g), median = median(g$aggression), mean = mean(g$aggression), sd = sd(g$aggression))))
write.csv(summary, "summary.csv", row.names = FALSE)
print(summary)
draw(ggplot(monkeys, aes(x = familiarity, y = aggression)) + geom_boxplot(), "monkeys_box.svg")

# What does the test assume?
monkeys_levene <- levene(monkeys$aggression, monkeys$familiarity)
print(monkeys_levene)

# Does familiarity matter?
kruskal <- kruskal.test(aggression ~ familiarity, data = monkeys)
print(kruskal)
mean_ranks <- aggregate(list(mean_rank = rank(monkeys$aggression)), monkeys["familiarity"], mean)
write.csv(mean_ranks, "ranks.csv", row.names = FALSE)
print(mean_ranks)

# Which groups differ?
library(rstatix)
dunn <- dunn_test(monkeys, aggression ~ familiarity)
dunn <- data.frame(pair = paste(dunn$group2, "-", dunn$group1), z = dunn$statistic, p = dunn$p, p_holm = dunn$p.adj)
write.csv(dunn, "pairs.csv", row.names = FALSE)
print(dunn)

# And the lobsters, by their ranks?
lobsters <- read.csv("data/CS2-lobsters.csv")
tests <- rbind(row("monkeys: Levene", monkeys_levene), row("monkeys: Kruskal-Wallis", kruskal),
  row("lobsters: Levene", levene(lobsters$weight, lobsters$diet)), row("lobsters: Kruskal-Wallis", kruskal.test(weight ~ diet, data = lobsters)))
write.csv(tests, "tests.csv", row.names = FALSE)
print(tests)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
