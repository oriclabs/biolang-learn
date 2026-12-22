# The lesson in base R: the distributions of the book's third chapter with R's own functions, its
# plots, and the tables the other programs write. The code is ours.
# Run from the lesson's folder, with data/ beside it.
blue <- "#569BBD"; red <- "#F05133"; green <- "#4C721D"; pale <- "#C6DEE9"; grey <- "#D9D9D9"
draw <- function(file, plot, width = 6, height = 3.2, margins = c(4.5, 4.5, 1, 1), panels = c(1, 1)) {
  svg(file, width = width, height = height)
  par(mar = margins, mfrow = panels)
  force(plot)
  invisible(dev.off())
}
# A normal curve with the areas between pairs of values filled.
normal_curve <- function(mean = 0, sd = 1, low = NULL, high = NULL, colour = blue, at = NULL, ...) {
  x <- seq(mean - 3.2 * sd, mean + 3.2 * sd, length.out = 201)
  plot(x, dnorm(x, mean, sd), type = "n", axes = FALSE, ylab = "", ...)
  for (i in seq_along(low)) {
    v <- seq(low[i], high[i], length.out = 201)
    polygon(c(low[i], v, high[i]), c(0, dnorm(v, mean, sd), 0), col = colour[i], border = NA)
  }
  lines(x, dnorm(x, mean, sd))
  if (!is.null(at)) axis(1, at)
}
shaded <- function(mean, sd, low, high, at, file) draw(file, normal_curve(mean, sd, low, high, at = at, xlab = ""), 4.2, 2.4, c(2.5, 1, 1, 1))
subtraction <- function(titles, low, high, file) draw(file, for (i in 1:3) normal_curve(0, 1, low[i], high[i], xlab = "", main = titles[i]), 6.4, 2, c(1, 1, 2.5, 1), c(1, 3))
# Squares with a letter in each, coloured by whether the letter is a success; row 1 is at the top.
squares <- function(file, m, success, xlab, ylab, width, height) draw(file, {
  n <- nrow(m); k <- ncol(m)
  plot(NULL, xlim = c(0.5, k + 0.5), ylim = c(n + 0.5, 0.5), xaxs = "i", yaxs = "i", axes = FALSE, xlab = xlab, ylab = ylab)
  rect(col(m) - 0.5, row(m) - 0.5, col(m) + 0.5, row(m) + 0.5, col = ifelse(m == success, blue, grey), border = "white")
  text(col(m), row(m), m)
  axis(1, 1:k); axis(2, 1:n, las = 1); box()
}, width, height)

# Count heads in three tosses.
tosses <- as.matrix(expand.grid(c = c("T", "H"), b = c("T", "H"), a = c("T", "H")))[, 3:1]
tosses <- tosses[order(rowSums(tosses == "H")), ]
heads <- data.frame(heads = 0:3, fair = as.vector(table(rowSums(tosses == "H"))) / 8, unfair = dbinom(0:3, 3, 0.7))
with(heads, cat(sprintf("%d heads: %.3f with a fair coin, %.3f with P(heads) = 0.70\n", heads, fair, unfair), sep = ""))
squares("coin_outcomes.svg", tosses, "H", "Toss", "Outcome", 3.8, 3.6)
columns <- function(x, y, xlab, ylab, file) draw(file, barplot(y, names.arg = x, col = blue, xlab = xlab, ylab = ylab))
columns(heads$heads, heads$fair, "Number of heads", "Probability", "coin_heads.svg")
trial <- data.frame(responders = 0:20, probability = dbinom(0:20, 20, 0.2))
cat(sprintf("20 patients, response 0.20: P(12 or more respond) %.6f\n", 1 - pbinom(11, 20, 0.2)))
columns(trial$responders, trial$probability, "Patients who respond", "Probability", "clinical_trial.svg")

# Find the expected value and the spread.
expect <- function(values, p) sum(values * p)
variance_of <- function(values, p) expect((values - expect(values, p))^2, p)
cat(sprintf("heads in three tosses: E = %.1f, variance %.2f, SD %.3f; unfair coin E = %.1f\n", expect(0:3, heads$fair), variance_of(0:3, heads$fair), sqrt(variance_of(0:3, heads$fair)), expect(0:3, heads$unfair)))

# A year costs 12 premiums of 79 dollars, and 20 dollars for each visit.
year <- function(visits) 12 * 79 + 20 * visits
costs <- data.frame(visits = c(1, 3, 4, 8), probability = c(0.3, 0.4, 0.2, 0.1))
costs$cost <- year(costs$visits)
costs$weighted <- costs$cost * costs$probability
mean_cost <- sum(costs$weighted)
costs$squared <- (costs$cost - mean_cost)^2 * costs$probability
var_cost <- sum(costs$squared)
partner <- year(1:2); partner_p <- c(0.4, 0.6)
mean_partner <- expect(partner, partner_p); var_partner <- variance_of(partner, partner_p)
cat(sprintf("employee: E = %.2f, variance %.2f, SD %.2f; five years %.0f\n", mean_cost, var_cost, sqrt(var_cost), 5 * mean_cost))
cat(sprintf("partner: E = %.2f, variance %.2f; both, if independent: E = %.2f, SD %.2f\n", mean_partner, var_partner, mean_cost + mean_partner, sqrt(var_cost + var_partner)))

# Count successes with the binomial distribution.
cat(sprintf("ten trials: proportion of successes %.1f; one trial with p = 0.35: mean 0.35, SD %.3f\n", mean(c(0, 1, 1, 1, 1, 0, 1, 1, 0, 0)), sqrt(0.35 * 0.65)))
cat(sprintf("orders of 1 success in 4 trials: %d; of 3 in 8: %d\n", choose(4, 1), choose(8, 3)))
cat(sprintf("of 40 people %.0f are expected to refuse, SD %.2f\n", 40 * 0.35, sqrt(40 * 0.35 * 0.65)))
# Every question of the lesson with its model and answer; later steps add theirs.
questions <- NULL
ask <- function(model, ...) {
  answers <- c(...)
  cat(sprintf("%s, %s: %.4f\n", model, names(answers), answers), sep = "")
  questions <<- rbind(questions, data.frame(question = names(answers), model = model, probability = unname(answers)))
}
ask("binomial", "1 of 4 people refuses" = dbinom(1, 4, 0.35), "3 of 8 people refuse" = dbinom(3, 8, 0.35), "at most 3 of 8 refuse" = pbinom(3, 8, 0.35),
    "1 of 5 smokers falls ill" = dbinom(1, 5, 0.3), "at most 1 of 5 smokers" = pbinom(1, 5, 0.3), "at least 1 of 5 smokers" = 1 - dbinom(0, 5, 0.3))

# Compare scores with the normal distribution.
# A small random number generator (Lehmer's, 1951), the same in every language: numbers between 0 and 1.
uniform <- function(count, seed) Reduce(function(s, i) (s * 48271) %% 2147483647, seq_len(count), seed, accumulate = TRUE)[-1] / 2147483647
normals <- qnorm(uniform(100000, 51))
draw("two_normals.svg", for (m in list(c(0, 1), c(19, 4))) {
  hist(m[1] + m[2] * normals, breaks = m[1] + m[2] * seq(-6, 6, 0.2), freq = FALSE, col = pale, xlim = m[1] + m[2] * c(-4, 4), yaxt = "n", xlab = "", ylab = "", main = sprintf("mean %d, SD %d", m[1], m[2]))
  curve(dnorm(x, m[1], m[2]), add = TRUE)
}, 7, 2.8, c(2.5, 1, 2.5, 1), c(1, 2))
draw("normals_together.svg", {
  curve(dnorm(x), -3.2, 3.2, xlim = c(-4, 32), yaxt = "n", xlab = "", ylab = "")
  curve(dnorm(x, 19, 4), 6.2, 31.8, add = TRUE)
}, 6, 2.4, c(2.5, 1, 1, 1))

z <- function(x, mean, sd) (x - mean) / sd
cat(sprintf("Student A, SAT 1800: Z = %.2f; Student B, ACT 24: Z = %.2f; an ACT score like A's: %.0f\n", z(1800, 1500, 300), z(24, 21, 5), 21 + z(1800, 1500, 300) * 5))
cat(sprintf("blood pressure at 30 years: 125 is Z = %.3f, 140 is Z = %.2f; at 65 years 140 is Z = %.2f\n", z(125, 115, 17.5), z(140, 115, 17.5), z(140, 136, 40)))
draw("sat_act.svg", for (e in list(list("SAT", 1500, 300, 1800, "Student A"), list("ACT", 21, 5, 24, "Student B"))) {
  curve(dnorm(x, e[[2]], e[[3]]), e[[2]] - 3.2 * e[[3]], e[[2]] + 3.2 * e[[3]], yaxt = "n", xlab = "", ylab = "", main = e[[1]])
  height <- dnorm(e[[4]], e[[2]], e[[3]])
  segments(e[[4]], 0, e[[4]], height, col = blue, lty = 2)
  text(e[[4]], height, e[[5]], pos = 4, col = blue)
}, 4.6, 4.4, c(2.5, 1, 2, 1), c(2, 1))

# Turn areas into probabilities.
shares <- pnorm(1:3) - pnorm(-(1:3))
cat(sprintf("within 1, 2 and 3 SD: %.4f, %.4f, %.4f; beyond 4 SD on either side 1 in %.0f\n", shares[1], shares[2], shares[3], 1 / (2 * pnorm(-4))))
draw("empirical_rule.svg", {
  normal_curve(0, 1, c(-3, -2, -1), 3:1, c("#F4DC00", green, blue), -3:3, xlab = "Standard deviations from the mean")
  y <- c(0.02, 0.12, 0.22)
  segments(-(3:1), y, 3:1, y)
  text(0, y, c("99.7%", "95%", "68%"), pos = 3)
}, 6, 3.4)

draw("normal_tails.svg", for (end in c(-0.8, 0.8)) {
  normal_curve(0, 1, -3.2, end, xlab = "", main = if (end < 0) "negative Z" else "positive Z")
  abline(v = 0, lty = 3)
}, 5.6, 2, c(1, 1, 2.5, 1), c(1, 2))
shaded(1500, 300, 540, 1800, seq(600, 2400, 300), "sat_below_1800.svg")
shaded(1500, 300, 1630, 2460, 1630, "sat_above_1630.svg")
subtraction(c("1", "\u2212 0.6676", "= 0.3324"), c(-3.2, -3.2, z(1630, 1500, 300)), c(3.2, z(1630, 1500, 300), 3.2), "subtract_tail.svg")
shaded(70, 3.3, 69, 74, c(69, 74), "heights_69_to_74.svg")
subtraction(c("0.8873", "\u2212 0.3809", "= 0.5063"), c(-3.2, -3.2, z(69, 70, 3.3)), z(c(74, 69, 74), 70, 3.3), "subtract_two.svg")
shaded(70, 3.3, 70 - 3.2 * 3.3, qnorm(0.4, 70, 3.3), 70, "height_40th.svg")

ask("normal", "a Z-score below 0.43" = pnorm(0.43), "SAT below 1800" = pnorm(1800, 1500, 300), "SAT of 1630 or more" = 1 - pnorm(1630, 1500, 300), "over 60, blood pressure of 140 or more" = 1 - pnorm(140, 136, 40),
    "man of 69 to 74 inches" = pnorm(74, 70, 3.3) - pnorm(69, 70, 3.3), "over 60, blood pressure of 130 to 145" = pnorm(145, 136, 40) - pnorm(130, 136, 40))
p <- c(0.8, 0.4, 0.95, 0.975)
percentiles <- data.frame(what = sprintf("%s, percentile %.1f", c("Z", "height of a man (in)", "SAT score", "height of a man (in)"), 100 * p), z = qnorm(p), value = qnorm(p, c(0, 70, 1500, 70), c(1, 3.3, 300, 3.3)))
with(percentiles, cat(sprintf("%s: Z = %.3f, value %.2f\n", what, z, value), sep = ""))

# Approximate a binomial with a normal.
draw("four_binomials.svg", for (s in list(c(10, 0, 6), c(30, 0, 10), c(100, 0, 22), c(300, 10, 50))) {
  k <- s[2]:s[3]
  plot(c(k - 0.5, max(k) + 0.5), dbinom(c(k, max(k)), s[1], 0.1), type = "s", col = blue, yaxt = "n", xlab = "", ylab = "", main = paste("n =", s[1]))
}, 6, 4.4, c(2.5, 1, 2.5, 1), c(2, 2))
between <- function(f, low, high) f(high) - (if (is.na(low)) 0 else f(low))
near <- function(x) pnorm(x, 80, 8)
approximation <- data.frame(smokers = c("59 or fewer", "69 to 71"), exact = c(pbinom(59, 400, 0.2), sum(dbinom(69:71, 400, 0.2))),
                            normal = c(near(59), between(near, 69, 71)), corrected = c(near(59.5), between(near, 68.5, 71.5)))
with(approximation, cat(sprintf("%s smokers of 400: exactly %.4f, normal %.4f, with a correction of 0.5 %.4f\n", smokers, exact, normal, corrected), sep = ""))
draw("continuity.svg", {
  curve(dnorm(x, 80, 8), 55, 105, yaxt = "n", xlab = "Smokers among 400", ylab = "")
  v <- seq(69, 71, 0.05)
  polygon(c(69, v, 71), c(0, dnorm(v, 80, 8), 0), col = blue, border = NA)
  lines(rep(seq(68.5, 71.5), each = 2), c(0, rep(dbinom(69:71, 400, 0.2), each = 2), 0), col = red, lwd = 1.5)
}, 6, 3)

# Check whether data are normal.
# The numbers of `name <- c(1, 2, ...)` in one of the book's R files, read as text.
numbers <- function(file, name) {
  text <- paste(readLines(file, warn = FALSE), collapse = " ")
  scan(text = sub("\\).*", "", sub(paste0(".*?", name, " <- c\\("), "", text, perl = TRUE)), sep = ",", quiet = TRUE)
}

qq <- function(values, ylab, main = "") {
  qqnorm(values, col = blue, pch = 19, main = main, xlab = "Theoretical quantiles", ylab = ylab)
  qqline(values)
}
fitted <- function(values, breaks, xlab, main = "", ylim = NULL) {
  bars <- hist(values, breaks = breaks, plot = FALSE)
  if (is.null(ylim)) ylim <- c(0, max(bars$density, dnorm(0, 0, sd(values))))
  plot(bars, freq = FALSE, col = blue, xlab = xlab, main = main, ylim = ylim)
  curve(dnorm(x, mean(values), sd(values)), add = TRUE)
}
both <- function(values, breaks, label, name) {
  draw(paste0(name, "_hist.svg"), fitted(values, breaks, label), 4.2, 3.4)
  draw(paste0(name, "_qq.svg"), qq(values, label), 4.2, 3.4)
}

men <- numbers("data/fcidMHeights-data.R", "obs") / 2.54
both(men, seq(59.5, 79.5, 2), "Male heights (in)", "male_heights")
samples <- lapply(c("n = 40" = "obs1", "n = 100" = "obs2", "n = 400" = "obs3"), numbers, file = "data/normalExamples-data.R")
draw("normal_samples_hist.svg", for (n in names(samples)) fitted(samples[[n]], seq(-4, 4, 0.5), "", n, c(0, 0.5)), 7.2, 2.8, c(2.5, 4.5, 2.5, 1), c(1, 3))
draw("normal_samples_qq.svg", for (n in names(samples)) qq(samples[[n]], "Observed", n), 7.2, 2.8, c(4.5, 4.5, 2.5, 1), c(1, 3))
nba <- read.csv("data/nba_heights.csv")$h_in
both(nba, seq(68.5, 90.5), "Height (in)", "nba")
poker <- numbers("data/pokerNormal.R", "obs")
# Bins hold their lower edge, as in the other programs.
draw("poker_hist.svg", {
  hist(poker, breaks = seq(-2000, 4000, 500), right = FALSE, freq = FALSE, col = blue, xlab = "Poker earnings (US$)", main = "")
  curve(dnorm(x, mean(poker), sd(poker)), add = TRUE)
}, 4.2, 3.4)
draw("poker_qq.svg", qq(poker, "Poker earnings (US$)"), 4.2, 3.4)
four <- lapply(setNames(paste0("obs", 1:4), paste("Data", 1:4)), numbers, file = "data/normalQuantileExer-data.R")
draw("four_qq.svg", for (n in names(four)) qq(four[[n]], "Observed", n), 6, 5.2, c(4.5, 4.5, 2.5, 1), c(2, 2))
skewed <- list(First = 0.3 * qchisq(uniform(25, 7), 1.4), Second = 16 - 2 * exp(0.8 * qnorm(uniform(50, 11))))
draw("skewed_qq.svg", for (n in names(skewed)) qq(skewed[[n]], "Observed", n), 6.4, 3, c(4.5, 4.5, 2.5, 1), c(1, 2))
scores <- c(79, 83, 57, 82, 94, 83, 72, 74, 73, 71, 66, 89, 78, 81, 78, 81, 88, 69, 77, 79)
draw("scores_hist.svg", {
  hist(scores, breaks = seq(50, 100, 5), right = FALSE, freq = FALSE, col = blue, xlab = "Scores", main = "")
  curve(dnorm(x, mean(scores), sd(scores)), add = TRUE)
}, 4.2, 3.4)
draw("scores_qq.svg", qq(scores, "Scores"), 4.2, 3.4)
women <- c(54, 55, 56, 56, 57, 58, 58, 59, 60, 60, 60, 61, 61, 62, 62, 63, 63, 63, 64, 65, 65, 67, 67, 69, 73)
both(women, seq(47.5, 77.5, 5), "Heights (in)", "female_heights")

sets <- c(list(men = men), samples, list("NBA players" = nba, poker = poker), four, list("exam scores" = scores, "women students" = women))
checked <- do.call(rbind, lapply(names(sets), function(name) {
  v <- sets[[name]]
  points <- qqnorm(v, plot.it = FALSE)
  data.frame(data = name, n = length(v), mean = mean(v), sd = sd(v), within = mean(abs(v - mean(v)) <= sd(v)), straightness = cor(points$x, points$y))
}))
with(checked, cat(sprintf("%s: n %d, mean %.2f, SD %.2f, within 1 SD %.2f, correlation in the plot %.3f\n", data, n, mean, sd, within, straightness), sep = ""))

# Count rare events with the Poisson distribution.
days <- qpois(uniform(365, 51), 4.4)
cat(sprintf("365 simulated days: %d heart attacks, mean %.2f, SD %.2f; the model's SD %.2f\n", as.integer(sum(days)), mean(days), sd(days), sqrt(4.4)))
counted <- data.frame(events = 0:max(days))
counted$days <- sapply(counted$events, function(k) sum(days == k))
counted$expected <- 365 * dpois(counted$events, 4.4)
columns(counted$events, counted$days, "Heart attacks in a day", "Days", "heart_attacks.svg")
week <- 4.4 * 7
cat(sprintf("exactly 2 in a week %.2e, at most 2 %.2e\n", dpois(2, week), ppois(2, week)))
cat(sprintf("leukemia in five years: %.1f cases expected\n", 319055000 * 0.2 * 30 / 1e6 * 5))
ask("Poisson", "4 heart attacks in a day" = dpois(4, 4.4), "at least 3 heart attacks in a week" = 1 - ppois(2, week))

# Wait for a success.
# R counts the failures before the success; the book counts all the trials.
first <- data.frame(trial = 1:14, probability = dgeom(0:13, 0.35))
columns(first$trial, first$probability, "Number of trials", "Probability", "first_success.svg")
cat(sprintf("trials until the first refusal: mean %.2f, SD %.2f\n", 1 / 0.35, sqrt(0.65 / 0.35^2)))
places <- combn(5, 2)
cat(sprintf("orders with the 4th success at attempt 6: %d, each with probability %.4f\n", ncol(places), 0.2^2 * 0.8^4))
orders <- t(apply(places[, ncol(places):1], 2, function(failed) ifelse(1:6 %in% failed, "F", "S")))
squares("extraction_orders.svg", orders, "S", "Extraction attempt", "Order", 4.2, 4)
ask("geometric", "first refusal at person 1" = dgeom(0, 0.35), "first refusal at person 2" = dgeom(1, 0.35), "first refusal at person 3" = dgeom(2, 0.35), "first refusal within 4 people" = pgeom(3, 0.35))
ask("negative binomial", "4th extraction at attempt 6" = dnbinom(2, 4, 0.8), "4th extraction at attempt 5" = dnbinom(1, 4, 0.8), "4th extraction within 5 attempts" = pnbinom(1, 4, 0.8))
ask("binomial", "heart attacks on 3 of 7 days" = dbinom(3, 7, 0.7))
ask("negative binomial", "2nd day with one is day 4" = dnbinom(2, 2, 0.7))
ask("geometric", "first day with one is day 5" = dgeom(4, 0.7))

# Sample without replacement.
cat(sprintf("50 deer are marked, and 5 of 40 caught later are: about %.0f deer\n", 50 / (5 / 40)))
ways <- choose(4, 3:0) * choose(5, 0:3)
cat(sprintf("samples of 3 out of 9 deer with 3, 2, 1 and 0 marked: %s = %d\n", paste(ways, collapse = " + "), choose(9, 3)))
draw("deer_samples.svg", {
  spots <- expand.grid(x = 1:3, marked = 3:0)
  plot(spots$x, spots$marked, pch = 19, cex = 4, col = ifelse(spots$x <= spots$marked, blue, grey), xlim = c(0.4, 5.4), ylim = c(-0.5, 3.5), axes = FALSE, xlab = "", ylab = "Marked deer in the sample")
  text(4.4, 3:0, paste(ways, "ways")); axis(2, 0:3); box()
}, 4.6, 3.2, c(1, 4.5, 1, 1))
ask("hypergeometric", "1 marked deer in 3, not put back" = dhyper(1, 4, 5, 3))
ask("binomial", "1 marked deer in 3, put back" = dbinom(1, 3, 4 / 9))
ask("hypergeometric", "6 smokers among 10 patients" = dhyper(6, 30, 90, 10), "at least 2 smokers among 10" = 1 - phyper(1, 30, 90, 10))

# Study two variables together.
both_costs <- rbind(c(0.18, 0.12), c(0.15, 0.25), c(0.04, 0.16), c(0.03, 0.07))
joint <- data.frame(employee = costs$cost, partner_968 = both_costs[, 1], partner_988 = both_costs[, 2], total = rowSums(both_costs), given_968 = proportions(both_costs, 1)[, 1], given_988 = proportions(both_costs, 1)[, 2])
with(joint, cat(sprintf("employee %.0f: total %.2f; then the partner pays 968 with %.3f, 988 with %.3f\n", employee, total, given_968, given_988), sep = ""))
cat(sprintf("partner: 968 with %.2f, 988 with %.2f\n", sum(joint$partner_968), sum(joint$partner_988)))
# The correlation of two variables from the table of their joint probabilities.
related <- function(xs, ys, p) {
  covariance <- sum(p * outer(xs - expect(xs, rowSums(p)), ys - expect(ys, colSums(p))))
  vx <- variance_of(xs, rowSums(p)); vy <- variance_of(ys, colSums(p))
  list(correlation = covariance / sqrt(vx * vy), sd_sum = sqrt(vx + vy + 2 * covariance), sd_difference = sqrt(vx + vy - 2 * covariance), sd_independent = sqrt(vx + vy))
}
couple <- related(costs$cost, partner, both_costs)
cat(sprintf("couple: correlation %.3f, SD of the sum %.2f, and %.2f if independent\n", couple$correlation, couple$sd_sum, couple$sd_independent))
practice <- related(c(1, 4), 1:2, rbind(c(0.2, 0.4), c(0.3, 0.1)))
cat(sprintf("practice table: P(X = 1 | Y = 2) %.2f, correlation %.3f, SD of X - Y %.2f\n", 0.4 / 0.5, practice$correlation, practice$sd_difference))
cat(sprintf("MCAT: SD of the total %.2f if the parts were independent, 10.6 in fact\n", sqrt(3 * 3^2 + 3.1^2)))
# Save the results.
save <- function(table, file) write.csv(table, file, row.names = FALSE)
save(heads, "heads.csv")
save(trial, "trial.csv")
save(costs, "costs.csv")
save(questions, "questions.csv")
save(percentiles, "percentiles.csv")
save(approximation, "approximation.csv")
save(checked, "datasets.csv")
save(counted, "days.csv")
save(first, "waiting.csv")
save(joint, "joint.csv")
cat("saved 10 tables and 34 plots\n")
