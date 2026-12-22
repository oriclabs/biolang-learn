# The lesson in base R: the models of the book's seventh chapter, their checks and predictions, with
# the tables the other programs write. The code is ours. Run from the lesson's folder, with data/
# beside it.
blue <- "#569BBD"; red <- "#F05133"; soft <- "#569BBD80"; soft_red <- "#F0513380"
draw <- function(file, plot, width = 6, height = 3.4, margins = c(4.5, 4.5, 1, 1), ...) {
  svg(file, width = width, height = height)
  par(mar = margins, ...)
  force(plot)
  invisible(dev.off())
}
boxes <- function(formula, data, labels, file, width = 4.8) draw(file, boxplot(formula, data, col = "#C6DEE9", xlab = labels[1], ylab = labels[2]), width, 3.4)
# Several plots in one figure. Each panel is a function that draws one of them.
panels <- function(sets, columns, file, width = 7, height = 3) draw(file, for (set in sets) set(), width, height, c(3, 3, 2, 1), mfrow = c(ceiling(length(sets) / columns), columns))
dots <- function(title, x, y, line = NULL, dashed = NULL, colour = soft) function() {
  plot(x, y, pch = 19, cex = 0.8, col = colour, main = title, font.main = 1, cex.main = 1, xlab = "", ylab = "")
  if (!is.null(line)) abline(line)
  if (!is.null(dashed)) abline(h = dashed, lty = 2)
}
histogram <- function(title, values, low, step, count) function() hist(values, breaks = low + 0:count * step, main = title, font.main = 1, cex.main = 1, xlab = "", ylab = "", col = blue)
# A histogram of residuals with the normal curve of the same SD, and a normal probability plot.
bars <- function(values, low, step, count) function() {
  hist(values, breaks = low + 0:count * step, freq = FALSE, ylim = c(0, max(hist(values, breaks = low + 0:count * step, plot = FALSE)$density, dnorm(0, 0, sd(values)))), main = "Histogram of the residuals", font.main = 1, cex.main = 1, xlab = "", ylab = "", col = blue)
  curve(dnorm(x, 0, sd(values)), add = TRUE)
}
quantiles <- function(values) function() {
  qqnorm(values, pch = 19, cex = 0.8, col = soft, main = "Normal probability plot", font.main = 1, cex.main = 1, xlab = "", ylab = "")
  qqline(values)
}
by_prediction <- function(f) dots("Residuals by prediction", fitted(f$model), resid(f$model), dashed = 0)

# See why age matters.
schools <- c("Primary", "LowerSecond", "HigherSecond", "Univ")
prevend <- transform(read.csv("data/prevend.samp.csv"), Statin = factor(Statin, 0:1, c("NonUser", "User")), Education_code = Education, Education = factor(Education, 0:3, schools), CVD = factor(CVD, 0:1, c("Absent", "Present")))
draw("statin_age_rfft.svg", {
  plot(prevend$Age, prevend$RFFT, pch = 19, col = ifelse(prevend$Statin == "User", soft_red, soft), xlab = "Age (years)", ylab = "RFFT score")
  abline(v = 4:8 * 10, lty = 2)
})
boxes(Age ~ Statin, prevend, c("Statin use", "Age (years)"), "statin_age.svg")
for (use in levels(prevend$Statin)) with(subset(prevend, Statin == use), cat(sprintf("%s: %d people, median age %.0f\n", use, length(Age), median(Age))))

# Adjust for age.
# A linear model, a row for each coefficient with its 95% interval, and a row for the whole model.
fit <- function(what, formula, rows) {
  model <- lm(formula, rows)
  s <- summary(model)
  found <- coef(s)
  ends <- confint(model)
  list(what = what, model = model, b = unname(coef(model)),
    terms = data.frame(what = paste0(what, ": ", rownames(found)), estimate = found[, 1], std_error = found[, 2], t = found[, 3], p = found[, 4], lower = ends[, 1], upper = ends[, 2], row.names = NULL),
    row = data.frame(what = what, n = nobs(model), coefficients = nrow(found), r_squared = s$r.squared, adj_r_squared = s$adj.r.squared, residual_sd = s$sigma, f = s$fstatistic[[1]], df = s$df[2], p = pf(s$fstatistic[[1]], s$fstatistic[[2]], s$fstatistic[[3]], lower.tail = FALSE)))
}
tell <- function(f) {
  cat(sprintf("%s: n %d, R2 %.4f, adjusted %.4f\n", f$what, f$row$n, f$row$r_squared, f$row$adj_r_squared))
  with(f$terms, cat(sprintf("    %s: %.4f, standard error %.4f, p = %.1e\n", sub(".*: ", "", what), estimate, std_error, p), sep = ""))
}
statin <- fit("RFFT by statin", RFFT ~ Statin, prevend)
with_age <- fit("RFFT by statin and age", RFFT ~ Statin + Age, prevend)
for (f in list(statin, with_age)) tell(f)
panels(list(histogram("RFFT scores", prevend$RFFT, 0, 10, 15), dots("RFFT by statin use (0 no, 1 yes)", as.integer(prevend$Statin) - 1, prevend$RFFT, statin$b)), 2, "rfft_statin.svg")
b <- with_age$b
cat(sprintf("aged 67: %.2f without statins, %.2f with; ten years more: %.2f\n", b[1] + 67 * b[3], b[1] + b[2] + 67 * b[3], 10 * b[3]))

# Check the residuals.
draw("statin_age_residuals.svg", {
  plot(prevend$Age, resid(with_age$model), pch = 19, col = soft, xlab = "Age (years)", ylab = "Residual")
  abline(h = 0, lty = 2)
})
checks <- function(f) list(by_prediction(f), quantiles(resid(f$model)))
panels(checks(with_age), 2, "statin_age_checks.svg")
support <- subset(read.csv("data/dds.discr.csv"), ethnicity %in% c("Hispanic", "White not Hispanic"))
spending <- fit("support by ethnicity and age", expenditures ~ ethnicity + age, support)
tell(spending)
panels(checks(spending), 2, "support_checks.svg")

# Count what each predictor adds.
shares <- function(f) {
  left <- var(resid(f$model)) / var(model.response(model.frame(f$model)))
  cat(sprintf("%s: R2 = 1 - %.4f = %.4f, adjusted 1 - %.4f x %d/%d = %.4f\n", f$what, left, 1 - left, left, f$row$n - 1, f$row$df, 1 - left * (f$row$n - 1) / f$row$df))
}
for (f in list(statin, with_age)) shares(f)

# Test the model and predict with it.
gender <- fit("RFFT by statin and gender", RFFT ~ Statin + Gender, prevend)
tell(gender)
b <- gender$b
cat(sprintf("means of the four groups: %.2f, %.2f, %.2f, %.2f\n", b[1], b[1] + b[3], b[1] + b[2], sum(b)))
with(with_age$row, cat(sprintf("%s: F = %.1f on 2 and %d degrees of freedom, p = %.1e\n", what, f, df, p)))
# The prediction for one new row, with the interval of the mean of such rows and of the row itself.
guess <- function(what, f, new) {
  average <- predict(f$model, new, interval = "confidence", se.fit = TRUE)
  single <- predict(f$model, new, interval = "prediction")
  cat(sprintf("%s: %.2f, mean %.2f to %.2f, new %.2f to %.2f\n", what, single[1], average$fit[2], average$fit[3], single[2], single[3]))
  data.frame(what = what, predicted = single[1], se_mean = average$se.fit, mean_lower = average$fit[2], mean_upper = average$fit[3], new_lower = single[2], new_upper = single[3])
}
user67 <- guess("RFFT of a statin user of 67", with_age, data.frame(Statin = "User", Age = 67))

# Give each category its own number.
boxes(RFFT ~ Education, prevend, c("Education", "RFFT score"), "education_rfft.svg", 6)
education <- fit("RFFT by education", RFFT ~ Education, prevend)
as_number <- fit("RFFT by education as a number", RFFT ~ Education_code, prevend)
for (f in list(education, as_number)) tell(f)
cat("mean scores: ", paste(sprintf("%.2f", tapply(prevend$RFFT, prevend$Education, mean)), collapse = ", "), "\n", sep = "")
cat("from the number: ", paste(sprintf("%.2f", as_number$b[1] + 0:3 * as_number$b[2]), collapse = ", "), "\n", sep = "")

# Adjust for more than age.
full <- fit("RFFT by statin, age, education and CVD", RFFT ~ Statin + Age + Education + CVD, prevend)
tell(full)
panels(checks(full), 2, "rfft_full_checks.svg")

# Let the slopes differ.
nhanes <- subset(read.csv("data/nhanes.samp.adult.500.csv"), !is.na(TotChol))
together <- fit("cholesterol by age and diabetes", TotChol ~ Age + Diabetes, nhanes)
crossed <- fit("cholesterol by age x diabetes", TotChol ~ Age * Diabetes, nhanes)
for (f in list(together, crossed)) tell(f)
two_lines <- function(title, f, extra) {
  b <- f$b
  cat(sprintf("%s: %.2f + %.4f age without diabetes, %.2f + %.4f age with\n", title, b[1], b[2], b[1] + b[3], b[2] + extra))
  function() {
    dots(title, nhanes$Age, nhanes$TotChol, colour = ifelse(nhanes$Diabetes == "Yes", soft_red, soft))()
    abline(b[1], b[2], col = blue, lwd = 2)
    abline(b[1] + b[3], b[2] + extra, col = red, lwd = 2)
  }
}
panels(list(two_lines("One slope for both", together, 0), two_lines("A slope for each", crossed, crossed$b[4])), 2, "cholesterol_lines.svg", 7, 3.2)
draw("cholesterol_residuals.svg", {
  plot(fitted(crossed$model), resid(crossed$model), pch = 19, col = soft, xlab = "Predicted cholesterol (mmol/L)", ylab = "Residual")
  abline(h = 0, lty = 2)
})
panels(list(bars(resid(crossed$model), -3, 0.5, 15), quantiles(resid(crossed$model))), 2, "cholesterol_normal.svg")

# Explore before you model.
grades <- c("light", "less than average", "average", "moderately heavy", "heavy")
birds <- transform(read.csv("data/forest.birds.csv"), grazing = factor(grazing.intensity, grades), log_area = log(patch.area), log_nearest = log(dist.nearest), log_larger = log(dist.larger), log_isolation = log(yrs.isolation))
birds$grazing_code <- as.integer(birds$grazing)
birds$grazed <- factor(ifelse(birds$grazing == "heavy", "heavy", "not heavy"), c("not heavy", "heavy"))
with(birds, cat(sprintf("%d patches: abundance %.1f to %.1f, median %.2f, mean %.2f\n", length(abundance), min(abundance), max(abundance), median(abundance), mean(abundance))))
draw("birds_abundance.svg", hist(birds$abundance, breaks = 0:8 * 5, main = "", xlab = "Birds per count", ylab = "Patches", col = blue))
draw("birds_box.svg", boxplot(birds$abundance, names = "56 patches", show.names = TRUE, ylab = "Birds per count", col = "#C6DEE9"), 4.8, 3.4)
panels(list(histogram("Area (hectares)", birds$patch.area, 0, 200, 9), histogram("Altitude (m)", birds$altitude, 50, 25, 9), histogram("Distance to the nearest patch", birds$dist.nearest, 0, 200, 8),
  histogram("Distance to a larger patch", birds$dist.larger, 0, 500, 9), histogram("Years of isolation", birds$yrs.isolation, 0, 10, 10), histogram("Grazing, 1 light to 5 heavy", birds$grazing_code, 0.5, 1, 5)), 3, "birds_predictors.svg", 7.2, 4.4)
panels(list(histogram("log area", birds$log_area, -3, 1, 11), histogram("log distance to the nearest", birds$log_nearest, 3, 0.5, 9), histogram("log distance to a larger", birds$log_larger, 3, 0.5, 11), histogram("log years of isolation", birds$log_isolation, 1.5, 0.5, 7)), 2, "birds_logs.svg", 7, 4.4)
numbers <- c("abundance", "log_area", "log_nearest", "log_larger", "altitude", "log_isolation")
draw("birds_matrix.svg", pairs(birds[c(numbers, "grazing_code")], pch = 19, cex = 0.6, col = soft), 8, 8)
correlations <- cor(birds[numbers])
for (a in numbers) cat(a, ": ", paste(sprintf("%.2f", correlations[a, ]), collapse = " "), "\n", sep = "")

# Choose a model.
choices <- list(fit("birds, first model", abundance ~ log_area + altitude + log_isolation + grazing, birds),
  fit("birds, without altitude", abundance ~ log_area + log_isolation + grazing, birds),
  fit("birds, without isolation", abundance ~ log_area + altitude + grazing, birds),
  fit("birds, area and grazing", abundance ~ log_area + grazing, birds),
  fit("birds, and distance to the nearest", abundance ~ log_area + grazing + log_nearest, birds),
  fit("birds, and distance to a larger", abundance ~ log_area + grazing + log_larger, birds),
  fit("birds, and both distances", abundance ~ log_area + grazing + log_nearest + log_larger, birds),
  fit("birds, area and heavy grazing", abundance ~ log_area + grazed, birds),
  fit("birds, area x heavy grazing", abundance ~ log_area * grazed, birds),
  fit("birds, every predictor", abundance ~ log_area + log_nearest + log_larger + altitude + log_isolation + grazing, birds))
for (f in choices) cat(sprintf("%s: R2 %.3f, adjusted %.3f\n", f$what, f$row$r_squared, f$row$adj_r_squared))
chosen <- choices[[8]]
for (f in choices[c(1, 4, 8, 10)]) tell(f)

# Check the model you chose.
left <- resid(chosen$model)
panels(list(bars(left, -20, 5, 8), quantiles(left)), 2, "birds_normal.svg")
panels(list(by_prediction(chosen), dots("Residuals by log area", birds$log_area, left, dashed = 0, colour = ifelse(birds$grazed == "heavy", soft_red, soft))), 2, "birds_residuals.svg")
boxes(left ~ birds$grazed, NULL, c("Grazing", "Residual"), "birds_residual_boxes.svg")
panels(checks(choices[[10]]), 2, "birds_full_checks.svg")

# Find the ANOVA inside the model.
test <- anova(lm(RFFT ~ Education, prevend))
cat(sprintf("ANOVA: F = %.4f on %d and %d, p = %.1e\n", test$`F value`[1], test$Df[1], test$Df[2], test$`Pr(>F)`[1]))
with(education$row, cat(sprintf("regression: F = %.4f on %d and %d, p = %.1e\n", f, coefficients - 1, df, p)))

# Practise on weights, days and trees.
babies <- na.omit(read.csv("data/babies.csv"))
two <- fit("birth weight by smoking and first birth", bwt ~ smoke + parity, read.csv("data/babies.csv"))
six <- fit("birth weight by six predictors", bwt ~ gestation + parity + age + height + weight + smoke, babies)
for (f in list(two, six)) tell(f)
off <- resid(six$model)
cat(sprintf("first baby: residual %.2f; variances %.2f and %.2f\n", off[1], var(off), var(babies$bwt)))
without <- function(f, outcome, all, rows) lapply(all, function(gone) fit(paste0(f$what, ", without ", gone), reformulate(setdiff(all, gone), outcome), rows))
fewer <- without(six, "bwt", c("gestation", "parity", "age", "height", "weight", "smoke"), babies)
by_column <- function(title, column) dots(title, babies[[column]], off, dashed = 0)
panels(list(histogram("Histogram of the residuals", off, -60, 10, 12), by_prediction(six), dots("In order of collection", seq_along(off), off, dashed = 0), by_column("By gestation (days)", "gestation"),
  by_column("By first birth", "parity"), by_column("By height (in)", "height"), by_column("By weight (lb)", "weight"), by_column("By smoking", "smoke")), 4, "babies_checks.svg", 8.6, 4.4)
named <- transform(babies, birth = factor(parity, 0:1, c("not first born", "first born")), mother = factor(smoke, 0:1, c("nonsmoker", "smoker")))
boxes(bwt ~ birth, named, c("", "Birth weight (oz)"), "babies_birth.svg")
boxes(bwt ~ mother, named, c("", "Birth weight (oz)"), "babies_smoke.svg")
draw("babies_matrix.svg", pairs(babies[c("bwt", "gestation", "age", "height", "weight")], pch = 19, cex = 0.5, col = soft), 7, 7)
load("data/low_bwt.Rdata")
toxemia <- fit("low birth weight by toxemia", birthwt ~ toxemia, low.bwt)
toxemia_age <- fit("low birth weight by toxemia and gestation", birthwt ~ toxemia + gestage, low.bwt)
for (f in list(toxemia, toxemia_age)) tell(f)
panels(c(list(dots("Residuals by gestation (weeks)", low.bwt$gestage, resid(toxemia_age$model), dashed = 0)), checks(toxemia_age)), 3, "toxemia_checks.svg", 7.8, 2.8)
absent <- read.csv("data/absenteeism.csv")
days <- fit("days absent by background, sex and learner", days ~ eth + sex + lrn, absent)
fewer_days <- without(days, "days", c("eth", "sex", "lrn"), absent)
trees <- fit("volume of cherry trees", volume ~ height + diam, read.csv("data/cherry.csv"))
students <- fit("grades of students", gpa ~ studyweek + sleepnight + out + gender, read.csv("data/gpa.csv"))
for (f in list(days, trees, students)) tell(f)
for (f in c(fewer, fewer_days)) cat(sprintf("%s: adjusted R2 %.4f\n", f$what, f$row$adj_r_squared))
tree <- sum(trees$b * c(1, 79, 11.3))
cat(sprintf("tree of 79 ft and 11.3 in: predicted %.2f, residual %.2f\n", tree, 24.2 - tree))

# Practise on categories and slopes.
prison <- read.csv("data/prison.csv")
treated <- do.call(rbind, lapply(1:3, function(i) data.frame(treatment = c("Therapeutic", "Neutral", "Absent")[i], pre = prison[[paste0("pre_trt", i)]], post = prison[[paste0("post_trt", i)]])))
treated$change <- treated$pre - treated$post
adults <- transform(read.csv("data/nhanes.samp.adult.500.csv"), Education = relevel(factor(Education), "8th Grade"))
models <- list(fit("prison, change by treatment", change ~ treatment, treated),
  fit("prison, after by before and treatment", post ~ pre + treatment, treated),
  fit("prison, after by before x treatment", post ~ pre * treatment, treated),
  fit("poverty by education", Poverty ~ Education, adults),
  fit("RFFT by statin x age", RFFT ~ Statin * Age, prevend))
load("data/antibiotics_2010.Rdata")
antibiotics <- fit("antibiotics by metropolitan area x degree", consumption ~ metro * edu, antibiotics.2010)
for (f in c(models, list(antibiotics))) tell(f)
by <- function(title, column) dots(title, antibiotics.2010[[column]], antibiotics.2010$consumption)
panels(list(by("By % women", "female"), by("By life expectancy (years)", "lifeexp"), by("By % illiterate", "illiteracy"), by("By 1,000 people per km²", "popdensity")), 2, "antibiotics.svg", 7, 4.8)
predictions <- rbind(user67, guess("birth weight with toxemia at 31 weeks (g)", toxemia_age, data.frame(toxemia = "Yes", gestage = 31)),
  guess("volume of a tree of 79 ft and 11.3 in", trees, data.frame(height = 79, diam = 11.3)),
  guess("poverty ratio with high school", models[[4]], data.frame(Education = "High School")),
  guess("after 73 before, without a tape", models[[2]], data.frame(pre = 73, treatment = "Absent")),
  guess("antibiotics, metropolitan, 10% with a degree", antibiotics, data.frame(metro = "Yes", edu = 10)))

every <- c(list(statin, with_age, spending, gender, education, as_number, full, together, crossed), choices, list(two, six), fewer, list(toxemia, toxemia_age, days), fewer_days, list(trees, students), models, list(antibiotics))
save <- function(rows, file) write.csv(rows, file, row.names = FALSE)
save(do.call(rbind, lapply(every, function(f) f$row)), "models.csv")
save(do.call(rbind, lapply(every, function(f) f$terms)), "coefficients.csv")
save(predictions, "predictions.csv")
save(data.frame(what = numbers, correlations), "correlations.csv")
