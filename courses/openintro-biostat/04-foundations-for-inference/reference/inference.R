# The lesson in base R: how sample means vary, confidence intervals and tests from the normal
# distribution, as in the book's fourth chapter, with the tables the other programs write. The code is ours.
# Run from the lesson's folder, with data/ beside it.
blue <- "#569BBD"; red <- "#F05133"; pale <- "#C6DEE9"; grey <- "#D9D9D9"
draw <- function(file, plot, width = 6, height = 3.2, margins = c(4.5, 4.5, 1, 1)) {
  svg(file, width = width, height = height)
  par(mar = margins)
  force(plot)
  invisible(dev.off())
}
histogram <- function(values, label, breaks, file) draw(file, hist(values, breaks = breaks, main = "", xlab = label, col = blue))
# The standard normal curve over areas (low, high, colour), with a word under some of its values.
area <- function(low, high, colour) {
  x <- seq(low, high, length.out = 201)
  polygon(c(low, x, high), c(0, dnorm(x), 0), col = colour, border = NA)
}
curve_plot <- function(areas, marks, file, more = NULL, top = 0.41) draw(file, {
  plot(NULL, xlim = c(-3.6, 3.6), ylim = c(-0.05, top), axes = FALSE, xlab = "", ylab = "")
  for (a in areas) area(a[[1]], a[[2]], a[[3]])
  force(more)
  curve(dnorm(x), -3.6, 3.6, n = 201, add = TRUE)
  text(marks, -0.03, names(marks))
}, 6, 2.6, c(0.5, 0.5, 0.5, 0.5))

# Take a sample from a population.
cdc <- read.csv("data/cdc.csv")
sampled <- read.csv("data/cdc.samp.csv")
mu <- mean(cdc$weight)
cat(sprintf("population: %d adults, mean weight %.1f lbs, SD %.2f\n", nrow(cdc), mu, sd(cdc$weight)))
cat(sprintf("sample: %d adults, mean weight %.1f lbs, SD %.2f\n", nrow(sampled), mean(sampled$weight), sd(sampled$weight)))
men <- sampled$weight[sampled$gender == "m"]
women <- sampled$weight[sampled$gender == "f"]
cat(sprintf("%d men %.1f lbs, %d women %.1f lbs: a difference of %.1f\n", length(men), mean(men), length(women), mean(women), mean(men) - mean(women)))
histogram(sampled$weight, "Weight (lbs)", seq(100, 400, 20), "weight_sample.svg")
histogram(women, "Weight of women (lbs)", seq(100, 400, 20), "weight_women.svg")

# Watch sample means vary.
# A small random number generator (Lehmer's, 1951), the same in every language, picks adults.
pick <- function(count, seed) {
  steps <- Reduce(function(s, i) (s * 48271) %% 2147483647, seq_len(count), seed, accumulate = TRUE)[-1]
  cdc$weight[floor(steps * 20000 / 2147483647) + 1]
}
sizes <- 1:500
growing <- data.frame(size = sizes, mean = tapply(pick(125250, 7), rep(sizes, sizes), mean))
settled <- growing[c(10, 50, 100, 250, 500), ]
with(settled, cat(sprintf("a sample of %d: mean weight %.1f\n", size, mean), sep = ""))
draw("means_by_size.svg", {
  plot(growing$size, growing$mean, type = "l", col = blue, xlab = "Sample size", ylab = "Mean weight (lbs)")
  abline(h = mu, col = red, lty = 2)
})
# One sample in each column.
picked <- matrix(pick(600000, 51), nrow = 60)
means <- colMeans(picked)
means200 <- colMeans(matrix(pick(200000, 11), nrow = 200))

sigma <- sd(cdc$weight)
# A histogram of sample means over bands 1, 2 and 3 standard errors to each side of the population's mean.
means_hist <- function(values, size, step, top, file) draw(file, {
  bars <- hist(values, breaks = seq(145, 196, step), plot = FALSE)
  plot(NULL, xlim = c(148, 192), ylim = c(0, top), xlab = "Sample mean (lbs)", ylab = "Frequency")
  for (k in 3:1) rect(mu - k * sigma / sqrt(size), 0, mu + k * sigma / sqrt(size), top, col = c(grey, "#E6E6E6", "#F2F2F2")[k], border = NA)
  plot(bars, col = blue, add = TRUE)
  abline(v = mu, col = red)
})
means_hist(means[1:1000], 60, 1, 100, "means_1000.svg")
means_hist(means, 60, 0.5, 450, "means_10000.svg")
means_hist(means200, 200, 1, 160, "means_n200.svg")
draw("means_qq.svg", {
  qqnorm(means, col = blue, pch = 19, cex = 0.6, main = "", xlab = "Theoretical quantiles", ylab = "Sample mean (lbs)")
  qqline(means)
}, 4.2, 3.4)

# Measure the standard error.
spread <- data.frame(size = c(60, 200), samples = c(10000, 1000), mean = c(mean(means), mean(means200)), sd = c(sd(means), sd(means200)))
spread$standard_error <- sigma / sqrt(spread$size)
with(spread, cat(sprintf("%.0f samples of %.0f: mean of the means %.2f, their SD %.3f, sigma / sqrt(n) %.3f\n", samples, size, mean, sd, standard_error), sep = ""))
error <- function(sd, n) sd / sqrt(n)
cat(sprintf("standard error from the one sample: %.2f\n", error(sd(sampled$weight), 60)))

# Build a confidence interval.
# How many standard errors to each side hold this share of a normal distribution.
z_star <- function(level) qnorm(1 - (1 - level) / 2)
interval <- function(what, average, sd, n, level) {
  margin <- z_star(level) * error(sd, n)
  data.frame(what = what, level = level, lower = average - margin, upper = average + margin)
}
tell <- function(i) cat(sprintf("%s, %.0f%%: %.2f to %.2f\n", i$what, 100 * i$level, i$lower, i$upper), sep = "")
weight <- mean(sampled$weight)
weight_sd <- sd(sampled$weight)
first <- rbind(interval("weight", weight, weight_sd, 60, 0.95), interval("weight of women", mean(women), sd(women), length(women), 0.95))
tell(first)

all_intervals <- data.frame(sample = 1:10000, mean = means, interval("", means, apply(picked, 2, sd), 60, 0.95)[c("lower", "upper")])
all_intervals$holds <- ifelse(all_intervals$lower <= mu & mu <= all_intervals$upper, "yes", "no")
shown <- head(all_intervals, 25)
cat(sprintf("intervals that hold the population's mean: %d of the first 25, %d of 10000\n", sum(shown$holds == "yes"), sum(all_intervals$holds == "yes")))
draw("intervals_25.svg", with(shown, {
  colours <- ifelse(holds == "yes", blue, red)
  plot(mean, sample, pch = 19, col = colours, xlim = c(140, 200), xlab = "Weight (lbs)", ylab = "Sample")
  abline(v = mu, lty = 2)
  segments(lower, sample, upper, sample, col = colours, lwd = 1.5)
}), 6, 4.2)

# Change the confidence level.
levels <- interval("weight", weight, weight_sd, 60, c(0.5, 0.99))
tell(levels)
cat(sprintf("z* for 50%%, 95%% and 99%%: %.3f, %.3f, %.3f\n", z_star(0.5), z_star(0.95), z_star(0.99)))
curve_plot(list(list(-2.576, 2.576, pale), list(-1.96, 1.96, blue)), c("-2.58" = -2.576, "-1.96" = -1.96, "0" = 0, "1.96" = 1.96, "2.58" = 2.576), "choosing_z.svg", {
  segments(-c(1.96, 2.576), c(0.42, 0.5), c(1.96, 2.576), c(0.42, 0.5))
  text(0, c(0.445, 0.525), c("95%: -1.96 to 1.96", "99%: -2.58 to 2.58"))
}, 0.54)
# One-sided intervals have all of the remaining share on one side.
one_sided <- function(what, average, sd, n, side, level) data.frame(what = what, side = side, level = level, bound = average + (if (side == "at least") -1 else 1) * qnorm(level) * error(sd, n))
bounds <- rbind(one_sided("weight", weight, weight_sd, 60, "at least", 0.95), one_sided("weight", weight, weight_sd, 60, "at most", 0.99))
with(bounds, cat(sprintf("%s, %.0f%% confident: %s %.2f\n", what, 100 * level, side, bound), sep = ""))

# Estimate the average BMI.
nhanes <- read.csv("data/nhanes.samp.adult.csv")
histogram(nhanes$BMI, "BMI", seq(15, 70, 2.5), "bmi.svg")
# The largest value, 69.0, looks like an error of recording, so the book leaves it out.
bmi <- nhanes$BMI[nhanes$BMI < 69]
cat(sprintf("BMI of %d adults: mean %.1f, SD %.1f, standard error %.2f\n", length(bmi), mean(bmi), sd(bmi), error(sd(bmi), length(bmi))))
bmi_interval <- interval("BMI", mean(bmi), sd(bmi), length(bmi), 0.95)
tell(bmi_interval)

# Test a hypothesis in five steps.
# The probability of a mean as far from the claimed value as this one, or farther.
test <- function(what, average, claimed, sd, n, alternative) {
  t <- (average - claimed) / error(sd, n)
  p <- switch(alternative, different = 2 * pnorm(-abs(t)), less = pnorm(t), more = 1 - pnorm(t))
  data.frame(what = what, alternative = alternative, mean = average, claimed = claimed, t = t, p = p)
}
excess <- sampled$weight - sampled$wtdesire
cat(sprintf("weight minus desired weight: mean %.1f lbs, SD %.2f\n", mean(excess), sd(excess)))
wishes <- rbind(test("weight minus desired weight", mean(excess), 0, sd(excess), 60, "different"), test("a mean of 7 lbs instead", 7, 0, sd(excess), 60, "different"))
with(wishes, cat(sprintf("%s: t = %.2f, p = %.6f\n", what, t, p), sep = ""))
curve_plot(list(list(-3.6, -1.06, blue), list(1.06, 3.6, blue)), c("-t" = -1.06, "0" = 0, "t" = 1.06), "p_two_sided.svg")
curve_plot(list(list(2, 3.6, blue)), c("0" = 0, "t" = 2), "p_one_sided.svg")

# Test the mercury in tuna and the hours of sleep.
hours <- nhanes$SleepHrsNight
cat(sprintf("sleep of %d adults: mean %.2f hours, SD %.2f\n", length(hours), mean(hours), sd(hours)))
asked <- rbind(test("mercury in tuna", 0.52, 0.5, 0.16, 23, "different"), test("hours of sleep", mean(hours), 7, sd(hours), length(hours), "less"), test("hours of sleep", mean(hours), 7, sd(hours), length(hours), "more"))
with(asked, cat(sprintf("%s, %s: t = %.3f, p = %.3f\n", what, alternative, t, p), sep = ""))
mercury <- asked$t[1]; sleep <- asked$t[2]
at_t <- function(t, others = NULL) c(others, setNames(t, sprintf("t = %.3f", t)))
curve_plot(list(list(-3.6, -mercury, blue), list(mercury, 3.6, blue), list(-3.6, -1.96, grey), list(1.96, 3.6, grey)), at_t(mercury, c("-1.96" = -1.96, "0" = 0, "1.96" = 1.96)), "p_tuna.svg")
curve_plot(list(list(-3.6, sleep, blue), list(-3.6, qnorm(0.05), grey)), at_t(sleep, c("-1.64" = qnorm(0.05), "0" = 0)), "p_sleep.svg")
curve_plot(list(list(sleep, 3.6, blue)), at_t(sleep), "p_sleep_more.svg")

# Compare tests with intervals.
tuna <- interval("mercury in tuna, 21 fish", 0.53, 0.16, 21, 0.95)
cat(sprintf("mercury in 21 tuna, 95%%: %.3f to %.3f ppm\n", tuna$lower, tuna$upper))
asleep <- one_sided("hours of sleep", mean(hours), sd(hours), length(hours), "at most", 0.95)
cat(sprintf("hours of sleep, 95%% confident: at most %.2f\n", asleep$bound))

# Choose one side or two.
sides <- rbind(test("t = 1.80", 1.8, 0, 1, 1, "different"), test("t = 1.80", 1.8, 0, 1, 1, "more"))
with(sides, cat(sprintf("t = 1.80, %s: p = %.3f\n", alternative, p), sep = ""))
curve_plot(list(list(qnorm(0.95), 3.6, pale), list(1.96, 3.6, blue), list(-3.6, -1.96, blue)), c("-1.96" = -1.96, "0" = 0, "1.96" = 1.96), "one_or_two_sides.svg", {
  segments(1.8, 0, 1.8, 0.28, col = red)
  text(1.8, 0.3, "t = 1.80", col = red)
})
cat(sprintf("tests at 0.05 of a true hypothesis: %d of 10000 reject it\n", sum(all_intervals$holds == "no")))

# Practise on more samples.
# This file is an R data file, in spite of its name.
load("data/blue_eggs_data.R")
gifted <- read.csv("data/gifted.csv")
samples <- list("blue-green chroma of eggs" = as.numeric(na.omit(blue_eggs_data$OR.BGC)), "height (cm)" = read.csv("data/bdims.csv")$hgt, "spending (US$)" = read.csv("data/thanksgiving_spend.csv")$spending,
                "age at first marriage" = read.csv("data/age_at_mar.csv")$age, "age at counting to 10 (months)" = gifted$count, "mother's IQ" = gifted$motheriq)
histogram(samples[[1]], "Blue-green chroma", seq(0.565, 0.64, 0.005), "blue_eggs.svg")
histogram(samples[[2]], "Height (cm)", seq(145, 200, 5), "adult_heights.svg")
histogram(samples[[3]], "Spending (US$)", seq(0, 300, 20), "spending.svg")
histogram(samples[[4]], "Age at first marriage", seq(10, 44, 2), "marriage_age.svg")
histogram(samples[[5]], "Age at counting to 10 (months)", seq(20, 40, 2), "gifted_count.svg")
histogram(samples[[6]], "Mother's IQ", seq(100, 135, 5), "gifted_mother_iq.svg")
practice <- data.frame(data = names(samples), n = lengths(samples), mean = sapply(samples, mean), sd = sapply(samples, sd))
practice$standard_error <- error(practice$sd, practice$n)
practice[c("lower", "upper")] <- with(practice, interval(data, mean, sd, n, 0.95))[c("lower", "upper")]
with(practice, cat(sprintf("%s: n %d, mean %.4f, SD %.4f, standard error %.4f, 95%% interval %.4f to %.4f\n", data, n, mean, sd, standard_error, lower, upper), sep = ""))
mothers <- test("mother's IQ", mean(gifted$motheriq), 100, sd(gifted$motheriq), 36, "different")
cat(sprintf("mother's IQ against 100: t = %.2f\n", mothers$t))
# Save the results.
save_table <- function(table, file) write.csv(table, file, row.names = FALSE)
# Each row is named by what it is about and its level or side.
named <- function(table, ...) { table$what <- paste(table$what, ..., sep = ", "); table }
intervals <- rbind(first, levels, bmi_interval, tuna)
bounds <- rbind(bounds, asleep)
tests <- rbind(wishes, asked, sides, mothers)
save_table(settled, "settled.csv")
save_table(spread, "standard_errors.csv")
save_table(shown, "samples_25.csv")
save_table(named(intervals, sprintf("%.0f%%", 100 * intervals$level)), "intervals.csv")
save_table(named(bounds, bounds$side, sprintf("%.0f%%", 100 * bounds$level)), "bounds.csv")
save_table(named(tests, tests$alternative), "tests.csv")
save_table(practice, "practice.csv")
cat("saved 7 tables and 22 plots\n")
