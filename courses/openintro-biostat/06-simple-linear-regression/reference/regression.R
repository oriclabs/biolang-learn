# The lesson in base R: the straight lines of the book's sixth chapter, their residuals, tests and
# intervals, with the tables the other programs write. The code is ours. Run from the lesson's
# folder, with data/ beside it.
blue <- "#569BBD"; red <- "#F05133"; soft <- "#569BBD80"
draw <- function(file, plot, width = 6, height = 3.4, margins = c(4.5, 4.5, 1, 1), ...) {
  svg(file, width = width, height = height)
  par(mar = margins, ...)
  force(plot)
  invisible(dev.off())
}
# Points, and a line with its intercept and slope.
scatter <- function(x, y, xlab, ylab, file, line = NULL, width = 6, height = 3.4, ...) draw(file, {
  plot(x, y, pch = 19, col = soft, xlab = xlab, ylab = ylab, ...)
  if (!is.null(line)) abline(line, col = red, lwd = 1.5)
}, width, height)
# Several plots in one figure. Each panel is a function that draws one of them.
panels <- function(sets, columns, file, width = 6, height = 3) draw(file, for (set in sets) set(), width, height, c(3, 3, 2, 1), mfrow = c(ceiling(length(sets) / columns), columns))
dots <- function(title, x, y, line = NULL, dashed = NULL) function() {
  plot(x, y, pch = 19, cex = 0.8, col = soft, main = title, font.main = 1, cex.main = 1, xlab = "", ylab = "")
  if (!is.null(line)) abline(line)
  if (!is.null(dashed)) abline(h = dashed, lty = 2)
}
# A histogram with the normal curve of the same SD, and a normal probability plot.
bars <- function(values, low, step, count) function() {
  hist(values, breaks = low + 0:count * step, freq = FALSE, ylim = c(0, max(hist(values, breaks = low + 0:count * step, plot = FALSE)$density, dnorm(0, 0, sd(values)))), main = "Histogram of the residuals", font.main = 1, cex.main = 1, xlab = "", ylab = "", col = blue)
  curve(dnorm(x, 0, sd(values)), add = TRUE)
}
quantiles <- function(values) function() {
  qqnorm(values, pch = 19, cex = 0.8, col = soft, main = "Normal probability plot", font.main = 1, cex.main = 1, xlab = "", ylab = "")
  qqline(values)
}
# Random numbers that every language can repeat: uniform ones between 0 and 1, and normal ones.
uniform <- function(count, seed) Reduce(function(s, i) (s * 48271) %% 2147483647, seq_len(count), seed * 1000003, accumulate = TRUE)[-1] / 2147483647
noise <- function(count, seed) qnorm(uniform(count, seed))

# Draw the points first.
frog <- subset(read.csv("data/frog.csv"), !is.na(body.size))
scatter(frog$body.size, frog$clutch.volume, "Body size (cm)", "Clutch volume (mm³)", "frog_clutch.svg")
prevend <- read.csv("data/prevend.samp.csv")
scatter(prevend$Age, prevend$RFFT, "Age (years)", "RFFT score", "rfft_age.svg")

# Fit the line with the smallest squares.
# The least squares line of one column by another, with its residuals and the test of its slope.
fit <- function(what, rows, x, y) {
  rows <- rows[!is.na(rows[[x]]) & !is.na(rows[[y]]), ]
  model <- lm(rows[[y]] ~ rows[[x]])
  found <- coef(summary(model))
  ends <- confint(model)
  list(what = what, x = rows[[x]], y = rows[[y]], model = model, line = unname(coef(model)), predicted = fitted(model), residuals = resid(model),
    row = data.frame(what = what, n = nrow(rows), intercept = found[1, 1], slope = found[2, 1], r = cor(rows[[x]], rows[[y]]), r_squared = summary(model)$r.squared, residual_sd = sigma(model),
      se_intercept = found[1, 2], se_slope = found[2, 2], t = found[2, 3], df = nrow(rows) - 2, p = found[2, 4], lower = ends[2, 1], upper = ends[2, 2]))
}
tell <- function(f) with(f$row, cat(sprintf("%s: %.4f %s %.4f x, r = %.3f, R2 = %.3f, n %d\n", what, intercept, if (slope < 0) "-" else "+", abs(slope), r, r_squared, n)))
rfft <- fit("RFFT score by age", prevend, "Age", "RFFT")
tell(rfft)
cat(sprintf("from the summary: slope %.2f, intercept %.2f\n", sd(rfft$y) / sd(rfft$x) * rfft$row$r, mean(rfft$y) - rfft$row$slope * mean(rfft$x)))
# Three people, and how far they are from the line.
marked <- c(500, 170, 218)
for (i in marked) cat(sprintf("age %d: score %d, predicted %.2f, residual %.2f\n", rfft$x[i], rfft$y[i], rfft$predicted[i], rfft$residuals[i]))
draw("rfft_line.svg", {
  plot(rfft$x, rfft$y, pch = 19, col = soft, xlab = "Age (years)", ylab = "RFFT score")
  abline(rfft$line, lwd = 1.5)
  segments(rfft$x[marked], rfft$predicted[marked], rfft$x[marked], rfft$y[marked], col = red, lty = 3, lwd = 2)
  points(rfft$x[marked], rfft$y[marked], pch = c(3, 8, 2), col = red, cex = 1.5, lwd = 2)
})
nhanes <- read.csv("data/nhanes.samp.adult.500.csv")
weight <- fit("weight by height (kg, cm)", nhanes, "Height", "Weight")
tell(weight)
scatter(weight$x, weight$y, "Height (cm)", "Weight (kg)", "weight_height.svg", weight$line)
tall <- weight$line[1] + weight$line[2] * 71 / 0.3937
cat(sprintf("5 feet 11 inches: %.2f kg or %.1f lb\n", tall, tall / 0.454))

# Look at what the line leaves over.
# The first half of the random numbers gives x, the second half the distance from the line.
u <- uniform(25, 1); v <- 4 * uniform(30, 2); w <- uniform(40, 3)
later <- function(count, seed) tail(noise(2 * count, seed), count)
made <- list(straight = data.frame(x = u, y = -8 * u + later(25, 1)), curved = data.frame(x = v, y = -2 * v^2 + later(30, 2)), fan = data.frame(x = w, y = 0.2 * w + (0.1 + w) * later(40, 3)))
made <- lapply(names(made), function(name) fit(name, made[[name]], "x", "y"))
titles <- c("Straight", "Curved", "Wider to the right")
panels(c(lapply(1:3, function(i) dots(titles[i], made[[i]]$x, made[[i]]$y, made[[i]]$line)), lapply(1:3, function(i) dots(paste0(titles[i], ": residuals"), made[[i]]$predicted, made[[i]]$residuals, dashed = 0))), 3, "line_shapes.svg", 7.2, 4.4)
residual_plot <- function(f, xlab, file, marks = NULL) draw(file, {
  plot(f$predicted, f$residuals, pch = 19, col = soft, xlab = xlab, ylab = "Residual")
  abline(h = 0, lty = 2)
  if (!is.null(marks)) points(f$predicted[marks], f$residuals[marks], pch = c(3, 8, 2), col = red, cex = 1.5, lwd = 2)
})
residual_plot(rfft, "Predicted RFFT score", "rfft_residuals.svg", marked)
residual_plot(weight, "Predicted weight (kg)", "weight_residuals.svg")

# Check that the residuals are normal.
normal_check <- function(f, low, step, count, file) panels(list(bars(f$residuals, low, step, count), quantiles(f$residuals)), 2, file, 7, 3)
normal_check(rfft, -70, 10, 13, "rfft_normal.svg")
normal_check(weight, -40, 20, 9, "weight_normal.svg")

# Measure how much the line explains.
share <- function(f) cat(sprintf("%s: variance %.2f, of the residuals %.2f, explained %.3f\n", f$what, var(f$y), var(f$residuals), 1 - var(f$residuals) / var(f$y)))
share(rfft)
share(weight)

# Put two groups on a line.
world <- read.csv("data/wdi.2011.csv")
world$log_mortality <- log(world$inf.mort)
panels(list(function() hist(world$inf.mort, breaks = 0:11 * 10, main = "Deaths per 1,000 births", font.main = 1, cex.main = 1, xlab = "", ylab = "", col = blue),
  function() hist(world$log_mortality, breaks = 0.5 + 0:9 * 0.5, main = "Logarithm", font.main = 1, cex.main = 1, xlab = "", ylab = "", col = blue)), 2, "mortality_hists.svg", 7, 3)
sanitation <- fit("log infant mortality by good sanitation", world, "sanit.access.num", "log_mortality")
tell(sanitation)
cat(sprintf("infant mortality: %.2f with poor sanitation, %.2f with good, ratio %.3f\n", exp(sanitation$line[1]), exp(sum(sanitation$line)), exp(sanitation$line[2])))
scatter(sanitation$x, sanitation$y, "Access to sanitation (0 low, 1 high)", "Log infant mortality", "sanitation.svg", sanitation$line, 4.8, 4, xlim = c(-0.5, 1.5), xaxp = c(0, 1, 1))
residual_plot(sanitation, "Predicted log infant mortality", "sanitation_residuals.svg")
normal_check(sanitation, -2, 0.5, 9, "sanitation_normal.svg")

# Watch for a point that turns the line.
states <- read.csv("data/census.2010.csv")
capital <- states$state == "District of Columbia"
with_dc <- fit("infant mortality by doctors, with DC", states, "doctors", "inf.mort")
without_dc <- fit("infant mortality by doctors, 50 states", states[!capital, ], "doctors", "inf.mort")
tell(with_dc)
tell(without_dc)
draw("doctors_dc.svg", {
  plot(with_dc$x, with_dc$y, pch = 19, col = ifelse(capital, red, soft), xlab = "Doctors per 100,000 people", ylab = "Infant mortality per 1,000")
  abline(with_dc$line, col = red, lwd = 1.5)
})
scatter(without_dc$x, without_dc$y, "Doctors per 100,000 people", "Infant mortality per 1,000", "doctors_states.svg", without_dc$line)
residual_plot(without_dc, "Predicted infant mortality", "doctors_residuals.svg")
normal_check(without_dc, -3, 1, 7, "doctors_normal.svg")

# Test the slope.
tell_slope <- function(f) with(f$row, cat(sprintf("%s: slope %.4f, standard error %.4f, t = %.2f, df %d, p = %.2e, 95%% %.4f to %.4f\n", what, slope, se_slope, t, df, p, lower, upper)))
tell_slope(without_dc)
tell_slope(rfft)

# Find the t-test inside the line.
low <- sanitation$y[sanitation$x == 0]
high <- sanitation$y[sanitation$x == 1]
as_row <- function(what, test) data.frame(what = what, difference = mean(high) - mean(low), standard_error = test$stderr, t = unname(test$statistic), df = unname(test$parameter), p = test$p.value)
same <- rbind(with(sanitation$row, data.frame(what = "slope of the line", difference = slope, standard_error = se_slope, t = t, df = df, p = p)),
  as_row("t-test, pooled SD", t.test(high, low, var.equal = TRUE)), as_row("t-test, Welch", t.test(high, low)))
with(same, cat(sprintf("%s: %.4f, standard error %.4f, t = %.2f, df %.2f, p = %.2e\n", what, difference, standard_error, t, df, p), sep = ""))

# Predict an average and a new person.
# At one value of x: the interval for the mean of y there, and the wider one for a new observation.
at <- function(f, what, value) {
  x <- f$x; y <- f$y
  mean_ends <- predict(lm(y ~ x), data.frame(x = value), interval = "confidence", se.fit = TRUE)
  new_ends <- predict(lm(y ~ x), data.frame(x = value), interval = "prediction")
  data.frame(what = what, at = value, predicted = new_ends[, 1], se_mean = mean_ends$se.fit, mean_lower = mean_ends$fit[, 2], mean_upper = mean_ends$fit[, 3], se_new = sqrt(mean_ends$se.fit^2 + f$row$residual_sd^2), new_lower = new_ends[, 2], new_upper = new_ends[, 3])
}
tell_at <- function(r) with(r, cat(sprintf("%s: %.2f, mean %.2f to %.2f, new %.2f to %.2f\n", what, predicted, mean_lower, mean_upper, new_lower, new_upper)))
sixty <- at(rfft, "RFFT score at age 60", 60)
tell_at(sixty)
ages <- seq(36, 81, length.out = 91)
band <- at(rfft, "band", ages)
draw("rfft_intervals.svg", {
  plot(rfft$x, rfft$y, pch = 19, cex = 0.8, col = "#569BBD40", ylim = c(-10, 140), xlab = "Age (years)", ylab = "RFFT score")
  lines(ages, band$predicted, col = blue, lwd = 2)
  for (side in c("mean_lower", "mean_upper")) lines(ages, band[[side]], col = red, lwd = 1.5)
  for (side in c("new_lower", "new_upper")) lines(ages, band[[side]], col = red, lwd = 1.5, lty = 2)
})

# Practise on judging a plot.
letters6 <- c("(a)", "(b)", "(c)", "(d)", "(e)", "(f)")
x <- 0:120 * 0.05
first <- list((x - 3)^2 - 4 + noise(121, 11), 3 * x + 10 + 2 * noise(121, 12), 3 * x + 10 + 20 * noise(121, 13), -(x - 3)^2 + 1 + 2 * noise(121, 14), -5 * x + 2 * noise(121, 15), noise(121, 16))
panels(lapply(1:6, function(i) dots(letters6[i], x, first[[i]])), 3, "shapes_1.svg", 7.2, 4.4)
x2 <- -3 + 0:140 * 0.05
second <- list(-0.5 * x2^3 + x2^2 + x2 + 2 * noise(141, 21), 2 * x2^4 - 0.5 * x2^3 + x2^2 + x2 + 30 * noise(141, 22), 3 * x2 + 2 * noise(141, 23), 3 * x2 + 20 * noise(141, 24), -3 * x2 + 10 * noise(141, 25), -3 * x2 + 5 * noise(141, 26))
panels(lapply(1:6, function(i) dots(letters6[i], x2, second[[i]])), 3, "shapes_2.svg", 7.2, 4.4)
# Two lines to imagine the residuals of, and two sets of residuals to judge.
simulated <- function(x, y) fit("simulated", data.frame(x = x, y = y), "x", "y")
hundred <- 1:100
guess <- list(simulated(hundred, 3 * hundred + 5 + 20 * noise(100, 31)), simulated(hundred, 4 * hundred + 5 + (101 - hundred) * noise(100, 32)))
panels(lapply(1:2, function(i) dots(letters6[i], guess[[i]]$x, guess[[i]]$y, guess[[i]]$line)), 2, "guess_residuals.svg", 7, 3)
many <- 1:300
trends <- list(simulated(many, many + many * noise(300, 33)), simulated(many, log(many) + 0.5 * noise(300, 34)))
panels(lapply(1:2, function(i) dots(letters6[i], trends[[i]]$x, trends[[i]]$residuals, dashed = 0)), 2, "residual_trends.svg", 7, 2.6)
# One point changed in each plot: its place in the list, its x, and its y.
fifty <- 1:50
outliers <- function(y, changes, file) {
  lines <- lapply(changes, function(change) {
    x <- replace(fifty, change[1], change[2])
    y <- replace(y, change[1], change[3])
    cat(sprintf("%s: slope %.2f with the point, %.2f without\n", file, simulated(x, y)$row$slope, simulated(x[-change[1]], y[-change[1]])$row$slope))
    simulated(x, y)
  })
  panels(lapply(1:3, function(i) dots(letters6[i], lines[[i]]$x, lines[[i]]$y, lines[[i]]$line)), 3, paste0(file, ".svg"), 7.2, 2.8)
}
falling <- -2 * fifty + 20 + 10 * noise(50, 41)
outliers(falling, list(c(50, 200, falling[50]), c(50, 200, -370), c(26, 26, falling[26] + 100)), "outliers_1")
rising <- 3 * fifty + 3 + 10 * noise(50, 41)
outliers(rising, list(c(50, -50, rising[50]), c(50, -50, -300), c(26, 26, rising[26] + 100)), "outliers_2")

# Practise on fitting a line.
body <- read.csv("data/bdims.csv")
shoulders <- fit("height by shoulder girth (cm)", body, "sho_gi", "hgt")
hips <- fit("weight by hip girth (kg, cm)", body, "hip_gi", "wgt")
scatter(shoulders$x, shoulders$y, "Shoulder girth (cm)", "Height (cm)", "shoulder_height.svg")
scatter(hips$x, hips$y, "Hip girth (cm)", "Weight (kg)", "hip_weight.svg")
murders <- fit("murders per million by poverty (%)", read.csv("data/murders.csv"), "perc_pov", "annual_murders_per_mil")
scatter(murders$x, murders$y, "Percent in poverty", "Annual murders per million", "murders.svg", murders$line)
cats <- fit("heart weight of cats by body weight (g, kg)", read.csv("data/cats.csv"), "Bwt", "Hwt")
scatter(cats$x, cats$y, "Body weight (kg)", "Heart weight (g)", "cats.svg", cats$line)
load("data/orange_guppies.Rdata")
fish <- transform(orange.guppies, relative_orange = orange.area / (length * height))
lengths <- fit("length of guppies by height", fish, "height", "length")
scatter(lengths$x, lengths$y, "Height", "Length", "guppies.svg", lengths$line)
panels(list(dots("Residuals by height", lengths$x, lengths$residuals, dashed = 0), quantiles(lengths$residuals)), 2, "guppies_checks.svg", 7, 3)
menu <- read.csv("data/starbucks.csv")
carbs <- fit("carbohydrates by calories (g)", menu, "calories", "carb")
panels(list(dots("Carbs (g) by calories", carbs$x, carbs$y, carbs$line), dots("Residuals by calories", carbs$x, carbs$residuals, dashed = 0), bars(carbs$residuals, -40, 10, 7)), 3, "starbucks_carbs.svg", 7.8, 2.8)
protein <- fit("protein by calories (g)", menu, "calories", "protein")
panels(list(dots("Protein (g) by calories", protein$x, protein$y, protein$line), dots("Residuals by calories", protein$x, protein$residuals, dashed = 0)), 2, "starbucks_protein.svg", 7, 3)
lunches <- fit("helmets by reduced-fee lunches (%)", read.csv("data/helmet.csv"), "lunch", "helmet")
scatter(lunches$x, lunches$y, "Children with a reduced-fee lunch (%)", "Bike riders with a helmet (%)", "helmets.svg", lunches$line)
practice <- list(shoulders, hips, murders, cats, lengths, carbs, protein, lunches)
for (f in practice) tell(f)

# Practise on tests and predictions.
colour <- fit("orange area of guppies by heterozygosity", fish, "MLH", "relative_orange")
panels(list(dots("Orange area by heterozygosity", colour$x, colour$y, colour$line), dots("Residuals by heterozygosity", colour$x, colour$residuals, dashed = 0), quantiles(colour$residuals)), 3, "guppies_orange.svg", 7.8, 2.8)
sizes <- fit("weight by height, active people (kg, cm)", body, "hgt", "wgt")
scatter(sizes$x, sizes$y, "Height (cm)", "Weight (kg)", "active_people.svg", sizes$line)
beer <- fit("blood alcohol by cans of beer", read.csv("data/bac.csv"), "beers", "bac")
scatter(beer$x, beer$y, "Cans of beer", "Blood alcohol (g/dL)", "beer.svg", beer$line)
# The couples whose ages are both known, with heights in inches.
couples <- subset(read.csv("data/husbands_wives.csv"), !is.na(age_wife))
couples <- transform(couples, husband_in = ht_husband / 25.4, wife_in = ht_wife / 25.4)
heights <- fit("wife's height by husband's (in)", couples, "husband_in", "wife_in")
scatter(heights$x, heights$y, "Husband's height (in)", "Wife's height (in)", "couples_height.svg", heights$line)
ages_of <- fit("wife's age by husband's", couples, "age_husband", "age_wife")
scatter(ages_of$x, ages_of$y, "Husband's age (years)", "Wife's age (years)", "couples_age.svg", ages_of$line)
tests <- list(colour, sizes, beer, heights, ages_of)
for (f in tests) tell_slope(f)
steady <- (ages_of$row$slope - 1) / ages_of$row$se_slope
cat(sprintf("is the slope of the ages 1? t = %.2f, p = %.5f\n", steady, 2 * pt(-abs(steady), 168)))
predictions <- rbind(sixty, at(shoulders, "height for a shoulder girth of 100 cm", 100), at(lengths, "length of a guppy of height 180", 180), at(ages_of, "age of the wife of a man of 55", 55))
for (i in 2:4) tell_at(predictions[i, ])

every <- do.call(rbind, lapply(c(list(rfft, weight, sanitation, with_dc, without_dc), practice, tests), function(f) f$row))
save <- function(rows, file) write.csv(rows, file, row.names = FALSE)
save(every[c("what", "n", "intercept", "slope", "r", "r_squared", "residual_sd")], "lines.csv")
save(every[c("what", "slope", "se_intercept", "se_slope", "t", "df", "p", "lower", "upper")], "slopes.csv")
save(same, "same_test.csv")
save(predictions, "predictions.csv")
