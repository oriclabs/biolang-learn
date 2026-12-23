# The course's own code (linear/collinearity.Rmd), and the tables the other programs write.
save <- function(t, file) write.csv(t, file, row.names = FALSE)

# Find two answers to one question.
A <- rbind(c(1, 0, 1), c(0, 1, -1), c(1, 1, 0))
for (x in list(c(1, 1, 0), c(0, 2, 1))) cat("a, b, c =", x, "gives", A %*% x, "\n")
cat("columns 3, rank", qr(A)$rank, "\n")

# See a design where sex and treatment are mixed up.
Sex <- c(0,0,0,0,1,1,1,1)
A <-   c(1,1,0,0,0,0,0,0)
B <-   c(0,0,1,1,0,0,0,0)
C <-   c(0,0,0,0,1,1,0,0)
D <-   c(0,0,0,0,0,0,1,1)
X <- model.matrix(~Sex+A+B+C+D-1)
mixed <- X
cat("mixed up: columns", ncol(X), "rank", qr(X)$rank, "\n")
cat("sex equals C + D:", all(Sex == C + D), "\n")

# Mix the sexes within each treatment.
Sex <- c(0,1,0,1,0,1,0,1)
X <- model.matrix(~Sex+A+B+C+D-1)
balanced <- X
cat("balanced: columns", ncol(X), "rank", qr(X)$rank, "\n")

# Watch the model fail, and work.
truth <- c(Sex = 2, A = 10, B = 11, C = 12, D = 13)
noise <- c(-0.3, 0.1, -0.4, 0.8, 0.2, -0.4, 0.2, 0.4)
estimate <- function(X) { y <- drop(X %*% truth) + noise; coef(lm(y ~ X - 1)) }
bad <- estimate(mixed)
good <- estimate(balanced)
cat("mixed up: R leaves out", colnames(mixed)[is.na(bad)], "and the others are", sprintf("%.2f", bad[!is.na(bad)]), "\n")
cat("balanced:", sprintf("%s %.2f", colnames(balanced), good), "\n")

# Two answers that fit equally well.
y <- drop(mixed %*% truth) + noise
means <- c(mean(y[1:2]), mean(y[3:4]), mean(y[5:6]), mean(y[7:8]))
answers <- sapply(c(0, 2, 100), function(sex) c(sex, means[1:2], means[3:4] - sex))
left <- apply(answers, 2, function(b) sum((y - mixed %*% b)^2))
cat(sprintf("sex effect %g: C %.2f, D %.2f, residual sum of squares %.4f\n", answers[1, ], answers[4, ], answers[5, ], left), sep = "")

# Save the results.
save(data.frame(design = c("three equations", "mixed up", "balanced"), columns = c(3, 5, 5), rank = c(2, qr(mixed)$rank, qr(balanced)$rank)), "ranks.csv")
save(data.frame(term = colnames(balanced), truth = truth, estimate = good), "balanced.csv")
save(data.frame(sex = answers[1, ], A = answers[2, ], B = answers[3, ], C = answers[4, ], D = answers[5, ], residual_ss = left), "answers.csv")
cat("saved ranks.csv balanced.csv answers.csv\n")
