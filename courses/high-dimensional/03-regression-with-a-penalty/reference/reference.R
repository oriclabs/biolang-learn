# The lesson in R, written by us: glmnet, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(glmnet))
suppressPackageStartupMessages(library(ggplot2))

draw <- function(plot, file, width = 4.8, height = 3.4) {
  if (endsWith(file, ".png")) png(file, width = width, height = height, units = "in", res = 200) else svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Why does ordinary regression fail?
study <- readRDS("data/methylation.rds")
sites <- assay(study)
samples <- as.data.frame(colData(study))
age <- samples$Age
by_sample <- t(sites)
panel <- c(
  "cg16241714", "cg14424579", "cg22736354", "cg02479575", "cg00864867", "cg25505610", "cg06493994",
  "cg04528819", "cg26297688", "cg20692569", "cg04084157", "cg22920873", "cg10281002", "cg21378206",
  "cg26005082", "cg12946225", "cg25771195", "cg26845300", "cg06144905", "cg27377450"
)
drawn <- c(37, 1, 25, 10, 18, 26, 17, 15, 24, 7, 4, 35, 5, 14, 20, 33, 30, 3, 9, 27, 32, 21, 13, 31, 22)
known <- as.data.frame(by_sample[drawn, panel])
new <- as.data.frame(by_sample[-drawn, panel])
known_age <- age[drawn]
new_age <- age[-drawn]
ordinary <- lm(known_age ~ ., data = known)
error_fit <- mean((known_age - fitted(ordinary))^2)
said <- predict(ordinary, new)
error_new <- mean((new_age - said)^2)
print(c(error_fit, error_new))

# What does a penalty do?
# A finer end of the search than glmnet's own, so that the last digits are settled.
fine <- list(thresh = 1e-14, maxit = 1e7)
long <- function(fit) {
  b <- as.matrix(coef(fit))[-1, ]
  at <- which(b != 0, arr.ind = TRUE)
  data.frame(term = rownames(b)[at[, 1]], lambda = fit$lambda[at[, 2]], coefficient = b[at])
}
ridge <- glmnet(as.matrix(known), known_age, alpha = 0, control = fine)
draw(ggplot(long(ridge), aes(log(lambda), coefficient, group = term)) + geom_hline(yintercept = 0, linetype = "dashed") + geom_line() + labs(x = "log of lambda"), "ridge.svg")
guess <- predict(ridge, as.matrix(new))
errors <- colMeans((new_age - guess)^2)
best <- which.min(errors)
print(c(ridge$lambda[best], errors[best]))
guesses <- data.frame(sample = setdiff(1:37, drawn), age = new_age, said = guess[, best])
draw(ggplot(rbind(data.frame(age = new_age, said, model = "ordinary"), data.frame(guesses[c("age", "said")], model = "ridge")), aes(age, said)) + geom_point() + geom_abline(linetype = "dashed") +
  facet_wrap(~model) + labs(y = "predicted age"), "guesses.svg", 6.4, 3.4)
write.csv(guesses, "guesses.csv", row.names = FALSE)
write.csv(data.frame(model = c("ordinary, samples of the fit", "ordinary, new samples", "ridge, new samples"), error = c(error_fit, error_new, errors[best])), "errors.csv", row.names = FALSE)

# Can the model choose the sites itself?
lasso <- glmnet(by_sample, age, control = fine)
draw(ggplot(long(lasso), aes(log(lambda), coefficient, group = term)) + geom_line() + labs(x = "log of lambda"), "lasso.svg")

# How large should the penalty be?
folds <- (0:36) %% 10 + 1
checked <- cv.glmnet(by_sample, age, foldid = folds, control = fine)
print(c(checked$lambda.min, checked$lambda.1se))
cv <- with(checked, data.frame(lambda, error = cvm, low = cvm - cvsd, high = cvm + cvsd))
draw(ggplot(cv, aes(log(lambda), error)) + geom_errorbar(aes(ymin = low, ymax = high), colour = "#999999") + geom_point(colour = "#e34948") +
  geom_vline(xintercept = log(c(checked$lambda.min, checked$lambda.1se)), linetype = "dashed") + labs(x = "log of lambda", y = "mean squared error"), "cv.svg")
kept <- function(fit, s) {
  b <- as.matrix(coef(fit, s = s))
  data.frame(term = rownames(b), coefficient = b[, 1])[b[, 1] != 0, ]
}
chosen <- kept(checked, "lambda.min")
write.csv(chosen, "sites.csv", row.names = FALSE)

# Is there something between the two?
half <- cv.glmnet(by_sample, age, alpha = 0.5, foldid = folds, control = fine)
two <- merge(chosen, kept(half, "lambda.min"), by = "term", all = TRUE, suffixes = c("_lasso", "_elastic"))
two[is.na(two)] <- 0
draw(ggplot(two[two$term != "(Intercept)", ], aes(coefficient_lasso, coefficient_elastic)) + geom_point() + geom_abline(linetype = "dashed") + labs(x = "lasso", y = "elastic net"), "elastic.svg")
penalties <- data.frame(model = c("lasso, least error", "lasso, simplest", "elastic net, least error", "elastic net, simplest"),
  lambda = c(checked$lambda.min, checked$lambda.1se, half$lambda.min, half$lambda.1se),
  sites = c(nrow(chosen), nrow(kept(checked, "lambda.1se")), nrow(kept(half, "lambda.min")), nrow(kept(half, "lambda.1se"))) - 1)
print(penalties)
write.csv(penalties, "penalties.csv", row.names = FALSE)

# Can smoking be told?
smokes <- as.integer(samples$smoker == "Yes")
yes_no <- suppressWarnings(cv.glmnet(by_sample, smokes, family = "binomial", foldid = (0:36) %% 5 + 1, control = fine))
print(kept(yes_no, "lambda.min"))

# How near are the coefficients that the course prints?
# The course's own code gave them, with random folds and glmnet's own end of the search.
usual <- glmnet(by_sample, age)
least <- tail(usual$lambda, 1)
goal <- function(fit) {
  b <- coef(fit, s = least)[-1]
  mean((age - predict(fit, by_sample, s = least))^2) / 2 + least * sum(abs(b) * apply(by_sample, 2, function(x) sqrt(mean((x - mean(x))^2))))
}
print(data.frame(search = c("glmnet's own end", "finer end"), sites = c(sum(coef(usual, s = least)[-1] != 0), sum(coef(lasso, s = least)[-1] != 0)), goal = c(goal(usual), goal(lasso))), digits = 8)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
