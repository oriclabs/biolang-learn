# The lesson in base R, written by us, with the functions that the course uses.
# Run from the lesson's folder, with data/ beside it.

# Is the deviance small enough?
people <- read.csv("data/diabetes.csv")
full <- glm(test_result ~ glucose * diastolic, family = binomial, data = people)
print(pchisq(full$deviance, full$df.residual, lower.tail = FALSE))

# What does the AIC say?
print(AIC(full))

# Which terms may go?
judge <- function(what, formula, rows) {
  m <- glm(formula, family = binomial, data = rows)
  data.frame(model = paste0(what, ": ", gsub(" ", "", deparse1(formula))), deviance = m$deviance, df = m$df.residual, aic = AIC(m),
    fit_p = pchisq(m$deviance, m$df.residual, lower.tail = FALSE), mcfadden = 1 - m$deviance / m$null.deviance)
}
step(full, test = "LRT")
diabetes <- lapply(list(test_result ~ glucose + diastolic + glucose:diastolic, test_result ~ glucose + diastolic, test_result ~ glucose, test_result ~ diastolic), function(f) judge("diabetes", f, people))

# How much does it explain?
print(diabetes[[2]]$mcfadden)

# How well do buds and cultivar tell where aphids sit?
roses <- read.csv("data/aphids.csv")
aphids <- lapply(list(aphids_present ~ buds + cultivar, aphids_present ~ cultivar, aphids_present ~ buds), function(f) judge("aphids", f, roses))
models <- do.call(rbind, c(diabetes, aphids))
write.csv(models, "models.csv", row.names = FALSE)
print(models)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
