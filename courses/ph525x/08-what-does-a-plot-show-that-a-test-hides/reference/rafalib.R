# The course's own code (eda/exploratory_data_analysis.Rmd), each figure saved, and the tables the other programs write.
library(rafalib)
picture <- function(file, plot, w = 7, h = 7) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE)

# Compare the heights with a normal curve.
load("data/father.son.rda")
x <- father.son$fheight
ps <- (seq(0, 99) + 0.5) / 100
qs <- quantile(x, ps)
normalqs <- qnorm(ps, mean(x), popsd(x))
picture("percentiles.svg", {
  plot(normalqs, qs, xlab = "Normal percentiles", ylab = "Height percentiles")
  abline(0, 1) ## identity line
})
cat(sprintf("%d fathers: mean %.2f inches, SD %.3f; the 10th percentile is %.2f, by the normal curve %.2f\n", length(x), mean(x), popsd(x), quantile(x, 0.1), qnorm(0.1, mean(x), popsd(x))))
percentiles <- data.frame(percentile = seq(0, 99) + 0.5, normal = normalqs, height = unname(qs))

# See the plot for numbers that are normal.
line <- function(v) unname(diff(quantile(v, c(0.25, 0.75))) / (2 * qnorm(0.75)))
picture("heights_qq.svg", {
  qqnorm(x)
  qqline(x)
})
shapes <- data.frame(what = "heights", slope = line(x), sd = sd(x), smallest = min(x), largest = max(x))
set.seed(1)
n <- 1000
x <- rnorm(n)
picture("normal_qq.svg", {
  qqnorm(x)
  qqline(x)
})
shapes <- rbind(shapes, data.frame(what = "normal numbers", slope = line(x), sd = sd(x), smallest = min(x), largest = max(x)))
with(shapes, cat(sprintf("%s: from %.2f to %.2f, SD %.3f, slope of the line %.3f\n", what, smallest, largest, sd, slope), sep = ""))

# Recognize fat tails.
dfs <- c(3, 6, 12, 30)
tails <- NULL
picture("fat_tails.svg", {
  mypar(2, 2)
  for (df in dfs) {
    x <- rt(1000, df)
    qqnorm(x, xlab = "t quantiles", main = paste0("d.f=", df), ylim = c(-6, 6))
    qqline(x)
    tails <- rbind(tails, data.frame(df = df, slope = line(x), beyond = sum(abs(x) > 3)))
  }
}, 7.5, 7.5)
with(tails, cat(sprintf("t with %.0f degrees of freedom: %d of 1000 numbers beyond 3, slope %.3f\n", df, beyond, slope), sep = ""))

# Look at data that are not normal.
load("data/exec.pay.rda")
picture("pay.svg", {
  mypar(1, 2)
  hist(exec.pay)
  qqnorm(exec.pay)
  qqline(exec.pay)
}, 10.5, 5.25)
within1 <- mean(abs(exec.pay - mean(exec.pay)) < sd(exec.pay))
cat(sprintf("%d chief executives: mean %.1f, SD %.1f, median %.0f; %.0f%% are within one SD of the mean\n", length(exec.pay), mean(exec.pay), sd(exec.pay), median(exec.pay), 100 * within1))

# Draw a boxplot.
picture("pay_box.svg", boxplot(exec.pay, ylab = "10,000s of dollars", ylim = c(0, 400)), 6, 6)
b <- boxplot(exec.pay, plot = FALSE)
pay <- data.frame(what = c("mean", "sd", "median", "lower end of the box", "upper end of the box", "end of the upper whisker", "points beyond", "largest"),
                  value = c(mean(exec.pay), sd(exec.pay), median(exec.pay), b$stats[2, 1], b$stats[4, 1], b$stats[5, 1], length(b$out), max(exec.pay)))
cat(sprintf("half of them earn %.1f to %.1f; %d points lie beyond the whiskers, the largest at %.0f\n", b$stats[2, 1], b$stats[4, 1], length(b$out), max(exec.pay)))

# Plot two measurements against each other.
x <- father.son$fheight
y <- father.son$sheight
picture("scatter.svg", plot(x, y, xlab = "Father's height in inches",
     ylab = "Son's height in inches",
     main = paste("correlation =", signif(cor(x, y), 2))))
cat(sprintf("correlation of fathers and sons: %.4f\n", cor(x, y)))

# Guess the height of a son.
groups <- split(y, round(x))
picture("strata.svg", boxplot(groups), 10.5, 5.25)
z <- (72 - mean(x)) / sd(x)
guess <- mean(y) + cor(x, y) * z * sd(y)
cat(sprintf("all sons: %.2f inches on average; sons of fathers of 72 inches: %.2f\n", mean(y), mean(y[round(x) == 72])))
cat(sprintf("a father of 72 inches is %.2f SDs above the mean; the correlation predicts a son of %.2f inches\n", z, guess))
strata <- data.frame(inches = as.numeric(names(groups)), sons = lengths(groups), mean = sapply(groups, mean), median = sapply(groups, median))

# Look at single strata.
picture("strata_qq.svg", {
  mypar(2, 2)
  for (i in c(5, 8, 11, 14)) {
    qqnorm(groups[[i]], main = paste0("X=", names(groups)[i], " strata"),
           ylim = range(y), xlim = c(-2.5, 2.5))
    qqline(groups[[i]])
  }
}, 7.5, 7.5)
some <- groups[c(5, 8, 11, 14)]
cat(sprintf("fathers of %s inches: %d sons, SD %.2f\n", names(some), lengths(some), sapply(some, sd)), sep = "")
cat(sprintf("all sons have an SD of %.2f; the correlation predicts %.2f within a stratum\n", sd(y), sqrt(1 - cor(x, y)^2) * sd(y)))

# Find the line through the averages.
r <- cor(x, y)
share <- r^2
x <- (x - mean(x)) / sd(x)
y <- (y - mean(y)) / sd(y)
means <- tapply(y, round(x * 4) / 4, mean)
fatherheights <- as.numeric(names(means))
picture("averages.svg", {
  mypar(1, 1)
  plot(fatherheights, means, ylab = "average of strata of son heights", ylim = range(fatherheights))
  abline(0, cor(x, y))
})
cat(sprintf("the line rises by %.3f SDs of the sons for each SD of the fathers; %.0f%% of the variance is explained\n", r, 100 * share))

# Save the results.
save(percentiles, "percentiles.csv")
save(shapes, "shapes.csv")
save(tails, "tails.csv")
save(pay, "pay.csv")
save(strata, "strata.csv")
save(data.frame(father = fatherheights, son = as.vector(means)), "averages.csv")
save(data.frame(what = c("correlation", "mean of the sons", "sons of fathers of 72 inches", "SDs above the mean", "predicted height"), value = c(r, mean(father.son$sheight), strata$mean[strata$inches == 72], z, guess)), "answers.csv")
cat("saved percentiles.csv shapes.csv tails.csv pay.csv strata.csv averages.csv answers.csv\n")
