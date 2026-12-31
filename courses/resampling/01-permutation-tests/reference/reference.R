# The lesson in R, written by us: permutation tests, in base R, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages(library(ggplot2))
draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# Look at the two groups
mice <- read.csv("data/mice_weight.csv")
draw(ggplot(mice, aes(diet, weight)) + geom_boxplot() + geom_jitter(width = 0.1) + labs(y = "weight (g)"), "mice.svg")

# How large is the difference?
means <- tapply(mice$weight, mice$diet, mean)
spreads <- tapply(mice$weight, mice$diet, IQR)
heavier <- diff(means)
wider <- diff(spreads)
write.csv(data.frame(diet = names(means), mice = c(table(mice$diet)), mean = means, iqr = spreads), "groups.csv", row.names = FALSE)

# Shuffle the labels
set.seed(2602)
shuffled <- function(values, measure, times) replicate(times, {
  mixed <- sample(values)
  measure(mixed[13:24]) - measure(mixed[1:12])
})
# Differences that are equal in theory may differ in the last digit, hence the small margin.
as_far <- function(found, seen) sum(abs(found) >= abs(seen) - 1e-9)
by_mean <- shuffled(mice$weight, mean, 1000)
draw(ggplot(data.frame(difference = by_mean), aes(difference)) + geom_histogram(binwidth = 0.25) + geom_vline(xintercept = heavier, colour = "blue", linewidth = 1) +
  labs(x = "difference of the means after a shuffle (g)", y = "shuffles"), "shuffles.svg")

# Go through every split
cents <- sort(round(mice$weight * 100))
halves <- combn(cents, 12)
splits <- ncol(halves)
apart <- abs(2 * colSums(halves) - sum(cents))

# Compare something other than the mean
by_range <- shuffled(mice$weight, IQR, 1000)
ranges <- 3 * halves[9, ] + halves[10, ] - halves[3, ] - 3 * halves[4, ]
gaps <- abs(ranges - rev(ranges))

# Choose a measure that fits the data
rats <- read.csv("data/rats_wheel.csv")
draw(ggplot(rats, aes(group, time)) + geom_boxplot() + geom_jitter(width = 0.1, height = 0) + labs(y = "time on the wheel (s)"), "rats.svg")
stayed <- tapply(rats$time == 300, rats$group, sum)
fewer <- unname(diff(stayed)) / 12
write.csv(data.frame(group = names(stayed), rats = 12, stayed = stayed, share = stayed / 12, median = tapply(rats$time, rats$group, median)), "rats.csv", row.names = FALSE)
by_share <- shuffled(rats$time, function(t) mean(t == 300), 1000)

# Ties count
k <- 7:12
ways <- data.frame(first = k, second = 19 - k, difference = (19 - 2 * k) / 12, splits = choose(19, k) * choose(5, 12 - k))
write.csv(ways, "ways.csv", row.names = FALSE)
draw(ggplot(ways, aes(difference, splits)) + geom_col() + geom_vline(xintercept = c(fewer, -fewer), colour = "blue", linewidth = 1) + labs(x = "difference of the shares"), "ways.svg")
exact <- data.frame(measure = c("mean weight", "range of weights", "share of rats"), observed = c(heavier, wider, fewer),
  at_least = c(sum(apart >= round(1200 * heavier)), sum(gaps >= round(400 * wider)), sum(ways$splits[abs(ways$difference) >= abs(fewer) - 1e-9])),
  larger = c(sum(apart > round(1200 * heavier)), sum(gaps > round(400 * wider)), sum(ways$splits[abs(ways$difference) > abs(fewer) + 1e-9])), splits = splits)
exact$p <- exact$at_least / splits
write.csv(exact, "exact.csv", row.names = FALSE)
print(fisher.test(cbind(stayed, 12 - stayed))$p.value)
found <- c(as_far(by_mean, heavier), as_far(by_range, wider), as_far(by_share, fewer))
write.csv(data.frame(measure = exact$measure, shuffles = 1000, p = (found + 1) / 1001), "shuffled.csv", row.names = FALSE)

# How many shuffles are enough?
p <- exact$p[1]
n <- 10^(2:5)
write.csv(data.frame(shuffles = format(n, scientific = FALSE, trim = TRUE), error = 100 * sqrt(p * (1 - p) / n)), "precision.csv", row.names = FALSE)
