# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
pairs_of <- function(m) {
  at <- which(upper.tri(m), arr.ind = TRUE)
  at <- at[order(at[, 1], at[, 2]), ]
  data.frame(pair = paste(rownames(m)[at[, 1]], "-", colnames(m)[at[, 2]]), r = m[at])
}
squares <- function(m, file) {
  long <- as.data.frame(as.table(m))
  names(long) <- c("var1", "var2", "cor")
  long$var1 <- as.character(long$var1)
  long$var2 <- as.character(long$var2)
  draw(ggplot(long, aes(x = var1, y = var2, fill = cor)) + geom_tile() + geom_text(aes(label = round(cor, 3)), color = "white", size = 4), file, ncol(m) + 1.6, 0.62 * ncol(m) + 0.9)
}

# Which of these four numbers go together?
arrests <- read.csv("data/CS3-usarrests.csv")
four <- c("murder", "assault", "urban_pop", "robbery")
draw(ggplot(arrests, aes(x = murder, y = robbery)) + geom_point(), "murder_robbery.svg")
draw(ggplot(arrests, aes(x = assault, y = urban_pop)) + geom_point(), "assault_urban.svg")
every_pair <- do.call(rbind, combn(four, 2, function(p) data.frame(pair = paste(p[1], "-", p[2]), first = arrests[[p[1]]], second = arrests[[p[2]]]), simplify = FALSE))
draw(ggplot(every_pair, aes(first, second)) + geom_point() + facet_wrap(vars(pair), scales = "free"), "every_pair.svg", 7.6, 4.8)

# How closely, in one number?
pearson <- cor(arrests[four])
print(pearson)
squares(pearson, "arrests_cor.svg")

# And by ranks?
ranks <- cor(arrests[four], method = "spearman")
print(ranks)
both <- cbind(pairs_of(pearson), rho = pairs_of(ranks)$r)
write.csv(both, "arrests.csv", row.names = FALSE)

# Which pairs of the states' numbers are strongest and weakest?
states <- read.csv("data/CS3-statedata.csv")
state_pearson <- cor(states[-1])
squares(state_pearson, "states_cor.svg")
state_pairs <- cbind(pairs_of(state_pearson), rho = pairs_of(cor(states[-1], method = "spearman"))$r)
print(state_pairs[c(which.min(state_pairs$r), which.max(state_pairs$r), which.min(abs(state_pairs$r))), ])

# Where do the two coefficients disagree?
state_pairs$difference <- state_pairs$r - state_pairs$rho
write.csv(state_pairs, "states.csv", row.names = FALSE)
print(head(state_pairs[order(-abs(state_pairs$difference)), ], 5))
draw(ggplot(states, aes(x = area, y = income)) + geom_point(), "area_income.svg")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
