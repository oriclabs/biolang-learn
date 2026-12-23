# The course's own code (linear/interactions_and_contrasts.Rmd), each figure saved, and the tables the other programs write.
suppressPackageStartupMessages({library(rafalib); library(RColorBrewer); library(contrast); library(multcomp)})
picture <- function(file, plot, w = 7, h = 7) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE)
a <- -0.25
lgth <- .1
# The arrows of the leg pairs, which the course draws in three figures.
arrow <- function(at, low, high, col) arrows(at + a, low, at + a, high, lwd = 3, col = col, length = lgth)
coefficients_of <- function(fit) { t <- summary(fit)$coefficients; data.frame(term = rownames(t), estimate = t[, 1], std_error = t[, 2], t = t[, 3], p = t[, 4]) }

# Look at the friction of each leg.
spider <- read.csv("data/spider_wolff_gorb_2013.csv", skip = 1, stringsAsFactors = TRUE)
picture("friction.svg", boxplot(spider$friction ~ spider$type * spider$leg, col = c("grey90", "grey40"), las = 2, main = "Comparison of friction coefficients of different leg pairs"), 10.5, 7)
spider$group <- factor(paste0(spider$leg, spider$type))
s <- split(spider$friction, spider$group)
groups <- data.frame(group = names(s), n = sapply(s, length), mean = sapply(s, mean), sd = sapply(s, sd))
with(groups, cat(sprintf("%s: %d values, mean %.4f, SD %.3f\n", group, n, mean, sd), sep = ""))

# Compare push and pull for one leg.
spider.sub <- spider[spider$leg == "L1", ]
fit <- lm(friction ~ type, data = spider.sub)
coefs <- coef(fit)
one <- coefficients_of(fit)
cat(sprintf("leg pair L1: pull %.4f, push - pull %.4f, p-value %.2g\n", coefs[1], coefs[2], one$p[2]))
X <- model.matrix(~ type, data = spider.sub)
picture("matrix_one.svg", imagemat(X, main = "Model matrix for linear model with one variable"))
set.seed(1) #same jitter in stripchart
picture("arrows_one.svg", {
  stripchart(split(spider.sub$friction, spider.sub$type), vertical = TRUE, pch = 1, method = "jitter", las = 2, xlim = c(0, 3), ylim = c(0, 2))
  cols <- brewer.pal(3, "Dark2")
  abline(h = 0)
  arrow(1, 0, coefs[1], cols[1])
  abline(h = coefs[1], col = cols[1])
  arrow(2, coefs[1], coefs[1] + coefs[2], cols[2])
  abline(h = coefs[1] + coefs[2], col = cols[2])
  legend("right", names(coefs), fill = cols, cex = .75, bg = "white")
})

# Add the leg to the model.
X <- model.matrix(~ type + leg, data = spider)
picture("matrix_two.svg", imagemat(X, main = "Model matrix for linear model with two factors"))
fitTL <- lm(friction ~ type + leg, data = spider)
coefs <- coef(fitTL)
two <- coefficients_of(fitTL)
with(two, cat(sprintf("%s: %.4f, standard error %.4f\n", term, estimate, std_error), sep = ""))
means <- sapply(s, mean)
ns <- sapply(s, length)[c(1, 3, 5, 7)]
w <- ns / sum(ns)
cat(sprintf("push - pull, each leg pair weighted by its size: %.4f\n", sum(w * (means[c(2, 4, 6, 8)] - means[c(1, 3, 5, 7)]))))
cat(sprintf("L1push: model %.4f, mean of the data %.4f\n", coefs[1] + coefs[2], means["L1push"]))
strips <- function() stripchart(s, vertical = TRUE, pch = 1, method = "jitter", las = 2, xlim = c(0, 11), ylim = c(0, 2))
key <- function(cols) legend("right", names(coefs), fill = cols, cex = .75, bg = "white")
picture("arrows_two.svg", {
  strips()
  cols <- brewer.pal(5, "Dark2")
  abline(h = 0)
  arrow(1, 0, coefs[1], cols[1])
  abline(h = coefs[1], col = cols[1])
  arrow(2, coefs[1], coefs[1] + coefs[2], cols[2])
  for (i in 3:5) {
    leg <- coefs[1] + coefs[i]
    arrow(2 * i - 3, coefs[1], leg, cols[i])
    segments(2 * i - 3 + a, leg, 2 * i - 2 + a, leg, lwd = 3, col = cols[i])
    arrow(2 * i - 2, leg, leg + coefs[2], cols[2])
  }
  key(cols)
}, 10.5, 7)

# Compare two legs with a contrast.
L3vsL2 <- contrast(fitTL, list(leg = "L3", type = "pull"), list(leg = "L2", type = "pull"))
cT <- L3vsL2$X
Sigma.hat <- sum(fitTL$residuals^2) / (nrow(X) - ncol(X)) * solve(t(X) %*% X)
cat("weights of the coefficients:", cT, "\n")
cat(sprintf("L3 - L2: %.4f, standard error %.4f, t %.2f\n", L3vsL2$Contrast, L3vsL2$SE, L3vsL2$testStat))
cat(sprintf("by matrices: %.4f, standard error %.4f\n", cT %*% coefs, sqrt(cT %*% Sigma.hat %*% t(cT))))

# Let each leg have its own push.
X <- model.matrix(~ type + leg + type:leg, data = spider)
picture("matrix_interactions.svg", imagemat(X, main = "Model matrix for linear model with interactions"))
fitX <- lm(friction ~ type + leg + type:leg, data = spider)
coefs <- coef(fitX)
full <- coefficients_of(fitX)
with(full, cat(sprintf("%s: %.4f, standard error %.4f, p-value %.2g\n", term, estimate, std_error, p), sep = ""))
picture("arrows_interactions.svg", {
  strips()
  cols <- brewer.pal(8, "Dark2")
  abline(h = 0)
  arrow(1, 0, coefs[1], cols[1])
  abline(h = coefs[1], col = cols[1])
  arrow(2, coefs[1], coefs[1] + coefs[2], cols[2])
  for (i in 3:5) {
    leg <- coefs[1] + coefs[i]
    arrow(2 * i - 3, coefs[1], leg, cols[i])
    segments(2 * i - 3 + a, leg, 2 * i - 2 + a, leg, lwd = 3, col = cols[i])
    arrow(2 * i - 2, leg, leg + coefs[2], cols[2])
    arrow(2 * i - 2, leg + coefs[2], leg + coefs[2] + coefs[i + 3], cols[i + 3])
  }
  key(cols)
}, 10.5, 7)

# Ask whether two legs differ in their push.
L2push.vs.pull <- contrast(fitX, list(leg = "L2", type = "push"), list(leg = "L2", type = "pull"))
cat(sprintf("push - pull in L2: %.4f, standard error %.4f\n", L2push.vs.pull$Contrast, L2push.vs.pull$SE))
C <- matrix(c(0, 0, 0, 0, 0, -1, 1, 0), 1)
L3vsL2interaction <- summary(glht(fitX, linfct = C))$test
cat(sprintf("push - pull in L3 against L2: %.4f, standard error %.4f, p-value %.2g\n", L3vsL2interaction$coefficients, L3vsL2interaction$sigma, L3vsL2interaction$pvalues))

# Ask about all legs at once.
variance <- anova(fitX)
cat(sprintf("%s: df %d, sum of squares %.3f, F %.1f, p-value %.2g\n", rownames(variance)[1:3], variance$Df[1:3], variance$`Sum Sq`[1:3], variance$`F value`[1:3], variance$`Pr(>F)`[1:3]), sep = "")
mu0 <- mean(spider$friction)
initial.ss <- sum((spider$friction - mu0)^2)
after.type.ss <- sum(sapply(split(spider$friction, spider$type), function(x) sum((x - mean(x))^2)))
cat(sprintf("sum of squares: %.3f with the mean only, %.3f with the type, %.3f less\n", initial.ss, after.type.ss, initial.ss - after.type.ss))

# Give each group its own mean.
X <- model.matrix(~ 0 + group, data = spider)
picture("matrix_groups.svg", imagemat(X, main = "Model matrix for linear model with group variable"))
fitG <- lm(friction ~ 0 + group, data = spider)
coefs <- coef(fitG)
picture("arrows_groups.svg", {
  strips()
  cols <- brewer.pal(8, "Dark2")
  abline(h = 0)
  for (i in 1:8) arrow(i, 0, coefs[i], cols[i])
  key(cols)
}, 10.5, 7)
groupL2push.vs.pull <- contrast(fitG, list(group = "L2push"), list(group = "L2pull"))
C <- matrix(c(0, 0, 1, -1, -1, 1, 0, 0), 1)
groupL3vsL2interaction <- summary(glht(fitG, linfct = C))$test
cat(sprintf("push - pull in L2: %.4f; in L3 against L2: %.4f, p-value %.2g\n", groupL2push.vs.pull$Contrast, groupL3vsL2interaction$coefficients, groupL3vsL2interaction$pvalues))

# Save the results.
save(groups, "groups.csv")
named <- function(model, t) { t$term <- paste0(model, ": ", t$term); t }
save(rbind(named("one leg", one), named("type + leg", two), named("type * leg", full)), "coefficients.csv")
# contrast() gives a p-value of 0 below 1e-16, so it is taken from its t here.
simple <- function(k) c(k$Contrast, k$SE, k$testStat, 2 * pt(-abs(k$testStat), k$df))
general <- function(k) c(k$coefficients, k$sigma, k$tstat, k$pvalues)
k <- rbind(simple(L3vsL2), simple(L2push.vs.pull), general(L3vsL2interaction), simple(groupL2push.vs.pull), general(groupL3vsL2interaction))
save(data.frame(question = c("L3 - L2", "push - pull in L2", "push - pull in L3 against L2", "push - pull in L2, by groups", "push - pull in L3 against L2, by groups"), estimate = k[, 1], std_error = k[, 2], t = k[, 3], p = k[, 4]), "contrasts.csv")
save(data.frame(term = rownames(variance), df = variance$Df, sum_sq = variance$`Sum Sq`, mean_sq = variance$`Mean Sq`, f = variance$`F value`, p = variance$`Pr(>F)`), "anova.csv")
cat("saved groups.csv coefficients.csv contrasts.csv anova.csv\n")
