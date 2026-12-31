# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8) {
  svg(file, width = width, height = 3.4)
  print(plot)
  invisible(dev.off())
}
qq <- function(values, file) {
  draw(ggplot(data.frame(x = values), aes(sample = x)) + stat_qq() + stat_qq_line(colour = "blue") +
    labs(x = "theoretical quantiles", y = "sample quantiles"), file)
}
box <- function(values, label, file) draw(ggplot(data.frame(y = values), aes(x = "", y = y)) + geom_boxplot() + labs(x = "", y = label), file, 3)

# Read and summarise the fish.
fish <- read.csv("data/CS1-onesample.csv")
drug <- read.csv("data/CS1-gastric_juices.csv", fileEncoding = "UTF-8-BOM")
describe <- function(what, v) {
  q <- unname(quantile(v))
  data.frame(what = what, n = length(v), mean = mean(v), sd = sd(v), min = q[1], q1 = q[2], median = q[3], q3 = q[4], max = q[5])
}
summaries <- rbind(describe("guppies (mm)", fish$length), describe("drug (s)", drug$dissolving_time))
write.csv(summaries, "summary.csv", row.names = FALSE)
print(summaries)
draw(ggplot(fish, aes(x = river, y = length)) + geom_boxplot(), "fish_box.svg")

# Are the data normal enough?
draw(ggplot(fish, aes(x = length)) + geom_histogram(bins = 15), "fish_hist.svg")
qq(fish$length, "fish_qq.svg")
normal_fish <- shapiro.test(fish$length)
print(normal_fish)

# What do other shapes look like?
# 200 values of each shape, from a small generator that gives the same ones in every language.
shares <- function(seed) {
  state <- seed
  sapply(1:200, function(i) {
    state <<- (state * 16807) %% 2147483647
    state / 2147483647
  })
}
shapes <- list(normal = qnorm(shares(1984)), uniform = 2 * shares(1985) - 1, t = qt(shares(1986), 5), exponential = -log(1 - shares(1987)))
looks <- do.call(rbind, lapply(names(shapes), function(name) {
  v <- shapes[[name]]
  draw(ggplot(data.frame(x = v), aes(x = x)) + geom_histogram(bins = 20) + labs(x = "sampled value"), paste0(name, "_hist.svg"))
  qq(v, paste0(name, "_qq.svg"))
  test <- shapiro.test(v)
  data.frame(shape = name, mean = mean(v), sd = sd(v), W = unname(test$statistic), p = test$p.value)
}))
write.csv(looks, "shapes.csv", row.names = FALSE)
print(looks)

# Is the mean 20 mm?
river <- data.frame(x = 5 + 0:200 * 0.15)
river$y <- dnorm(river$x, 20, 5)
draw(ggplot(river, aes(x = x, y = y)) + geom_area(fill = "#BFBFBF") + geom_vline(xintercept = 20, colour = "#c44101") +
  geom_point(data = data.frame(x = fish$length, y = 0)) + labs(x = "length (mm)", y = "probability density"), "claim.svg")
t_fish <- t.test(fish$length, mu = 20)
print(t_fish)

# What if the data are not normal?
draw(ggplot(fish, aes(x = length)) + geom_histogram(bins = 10) + geom_vline(xintercept = median(fish$length), colour = "red"), "fish_median.svg")
box(fish$length, "length", "fish_symmetry.svg")
v_fish <- suppressWarnings(wilcox.test(fish$length, mu = 20))
print(v_fish)

# Does the drug need 45 seconds?
draw(ggplot(drug, aes(x = dissolving_time)) + geom_histogram(bins = 4), "drug_hist.svg")
box(drug$dissolving_time, "dissolving_time", "drug_box.svg")
qq(drug$dissolving_time, "drug_qq.svg")
all <- list("guppies: Shapiro-Wilk" = normal_fish, "guppies: t-test against 20" = t_fish, "guppies: Wilcoxon against 20" = v_fish,
  "drug: Shapiro-Wilk" = shapiro.test(drug$dissolving_time), "drug: t-test against 45" = t.test(drug$dissolving_time, mu = 45),
  "drug: Wilcoxon against 45" = wilcox.test(drug$dissolving_time, mu = 45))
tests <- data.frame(test = names(all), statistic = sapply(all, function(a) unname(a$statistic)), p = sapply(all, function(a) a$p.value))
write.csv(tests, "tests.csv", row.names = FALSE)
print(tests, row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
