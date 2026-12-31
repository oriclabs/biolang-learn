# Certified answers of NIST, found in base R. The code is ours. Run from the lesson's folder, with data/ beside it.
numbers <- function(name) read.table(sprintf("data/%s.dat", name), skip = 60)
rows <- list()
add <- function(question, value) rows[[length(rows) + 1]] <<- data.frame(question, value)

# How do you test a program that computes?
y <- numbers("NumAcc4")$V1
n <- length(y)

# Can a mean and a spread go wrong?
short_way <- (sum(y^2) - n * mean(y)^2) / (n - 1)
cat("variance by the short formula", short_way, "and by R", var(y), "\n")
add("mean", mean(y))
add("standard deviation", sd(y))

# Do nine groups differ when the first thirteen digits are the same?
cells <- numbers("SmLs09")
anova_of <- function(v) anova(lm(v ~ factor(cells$V1)))
cat("F without a constant taken off", suppressWarnings(anova_of(cells$V2))$`F value`[1], "\n")
a <- anova_of(cells$V2 - 1e12)
add("F of the groups", a$`F value`[1])
add("R squared of the groups", a$`Sum Sq`[1] / sum(a$`Sum Sq`))

# What if the columns say almost the same?
work <- setNames(numbers("Longley"), c("y", paste0("x", 1:6)))
fit <- summary(lm(y ~ ., work))$coefficients
add("effect of prices", fit["x1", 1])
add("its standard error", fit["x1", 2])

# How far does a curve of the tenth degree go?
filip <- setNames(numbers("Filip"), c("y", "x"))
usual <- coef(lm(y ~ poly(x, 10, raw = TRUE), filip))
cat("the tenth power by default:", usual[[11]], "\n")
strict <- coef(lm(y ~ poly(x, 10, raw = TRUE), filip, tol = 1e-12))
add("tenth power of the curve", strict[[11]])

# What if there is no formula for the answer?
misra <- setNames(numbers("Misra1a"), c("y", "x"))
curve <- nls(y ~ b1 * (1 - exp(-b2 * x)), misra, start = list(b1 = 500, b2 = 1e-4), control = nls.control(tol = 1e-7))
add("most that is taken up", coef(curve)[["b1"]])
add("how fast it is taken up", coef(curve)[["b2"]])

# How many digits are right?
out <- do.call(rbind, rows)
out$certified <- c(10000000.2, 0.1, 2001, 0.470712773465067, 15.0618722713733, 84.9149257747669, -0.402962525080404e-04, 238.94212918, 5.5015643181e-04)
off <- abs(out$value - out$certified) / abs(out$certified)
print(cbind(out[1:3], digits = round(pmin(15, -log10(off)), 1)), digits = 12)
write.csv(out[1:2], "answers.csv", row.names = FALSE, quote = FALSE)
