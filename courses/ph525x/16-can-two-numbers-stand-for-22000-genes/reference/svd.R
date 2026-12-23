# The course's own code (highdim/svd.Rmd and highdim/mds.Rmd), each figure saved, and the tables the other programs write.
suppressMessages({ library(rafalib); library(MASS) })
picture <- function(file, plot, w = 7, h = 5) { svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)
# The sign of a component means nothing: here its first sample is positive.
turned <- function(v) v * sign(v[1])

# Let the SVD find the rotation.
set.seed(1)
n <- 100
y <- t(mvrnorm(n, c(0, 0), matrix(c(1, 0.95, 0.95, 1), 2, 2)))
s <- svd(y)
u <- abs(sqrt(2) * s$u)
cat(sprintf("the rotation times the square root of 2, without signs: %.3f %.3f %.3f %.3f\n", u[1, 1], u[1, 2], u[2, 1], u[2, 2]))
PC1 <- s$d[1] * turned(s$v[, 1])
PC2 <- s$d[2] * turned(s$v[, 2])
picture("twins.svg", plot(PC1, PC2, xlim = c(-3, 3), ylim = c(-3, 3)))
cat(sprintf("the first component holds %.1f%% of the sum of squares\n", s$d[1]^2 / sum(s$d^2) * 100))

# Rebuild 500 genes from their components.
load("data/tissuesGeneExpression.rda") # the data of the package tissuesGeneExpression
set.seed(1)
ind <- sample(nrow(e), 500)
Y <- t(apply(e[ind, ], 1, scale))
s <- svd(Y)
U <- s$u
V <- s$v
D <- diag(s$d)
rebuilt <- function(k) U[, 1:k] %*% D[1:k, 1:k] %*% t(V[, 1:k])
all_of_them <- max(abs(Y - rebuilt(189)))
fewer <- max(abs(Y - rebuilt(185)))
cat(sprintf("largest error with 189 components: %s; with 185: %s\n", if (all_of_them < 1e-10) "none" else all_of_them, if (fewer < 1e-10) "none" else fewer))
picture("singular_values.svg", plot(s$d))
share <- s$d^2 / sum(s$d^2) * 100
picture("explained.svg", plot(share, ylab = "Percent variability explained"))
picture("explained_total.svg", plot(cumsum(share), ylab = "Percent variability explained", ylim = c(0, 100), type = "l"))
k <- 95
resid <- Y - rebuilt(k)
picture("residuals.svg", boxplot(resid, ylim = quantile(Y, c(0.01, 0.99)), range = 0))
lost <- var(as.vector(resid)) / var(as.vector(Y))
cat(sprintf("first component %.1f%%, first ten %.1f%%; with 95 components %.1f%% is lost, from D %.1f%%\n", share[1], sum(share[1:10]), lost * 100, (1 - sum(s$d[1:k]^2) / sum(s$d^2)) * 100))

# See what repeated columns do.
set.seed(1)
m <- 100
x <- rnorm(m)
noise <- rnorm(2 * m, 0, 0.01)
Y2 <- cbind(x, x) + noise
two <- svd(Y2)$d
x <- rnorm(m)
Y25 <- replicate(25, x) + rnorm(25 * m, 0, 0.01)
many <- svd(Y25)$d
cat(sprintf("first component of 2 equal columns: %.4f%%, of 25: %.4f%%\n", two[1]^2 / sum(two^2) * 100, many[1]^2 / sum(many^2) * 100))

# Draw a map of the samples.
colind <- tissue %in% c("kidney", "colon", "liver")
mat <- e[, colind]
group <- factor(tissue[colind])
s <- svd(mat - rowMeans(mat))
v <- apply(s$v, 2, turned)
PC <- function(i) s$d[i] * v[, i]
map <- function(file, a, b, xlab, ylab, at, cex) picture(file, {
  mypar(1, 1)
  plot(a, b, pch = 21, bg = as.numeric(group), xlab = xlab, ylab = ylab)
  legend(at, levels(group), col = seq(along = levels(group)), pch = 15, cex = cex)
}, 5.25, 5.25)
map("map.svg", PC(1), PC(2), "PC1", "PC2", "bottomright", 1.5)
picture("explained_tissues.svg", plot(s$d^2 / sum(s$d^2)))
map("map_3_4.svg", PC(3), PC(4), "PC3", "PC4", "bottomright", 1.5)
explained <- s$d^2 / sum(s$d^2)
cat(sprintf("%d samples; components 1 and 2 hold %.1f%% and %.1f%%, 3 and 4 %.1f%% and %.1f%%\n", ncol(mat), explained[1] * 100, explained[2] * 100, explained[3] * 100, explained[4] * 100))

# Draw it from the distances alone.
d <- dist(t(mat))
mds <- apply(cmdscale(d), 2, turned)
map("map_distances.svg", mds[, 1], mds[, 2], "First dimension", "Second dimension", "bottomleft", 1)
picture("same_map.svg", {
  mypar(1, 2)
  for (i in 1:2) {
    plot(mds[, i], PC(i), main = paste("PC", i), xlab = "mds[, i]", ylab = "s$d[i] * s$v[, i]")
    abline(0, 1)
  }
}, 10.5, 5.25)
cat(sprintf("largest difference between the two maps: %s\n", if (max(abs(mds - cbind(PC(1), PC(2)))) < 1e-6) "none" else "some"))
flat <- dist(cbind(PC(1), PC(2)))
cat(sprintf("correlation of the distances on the map with the true ones: %.3f\n", cor(d, flat)))

# Save the results.
save(data.frame(component = 1:20, d = svd(Y)$d[1:20], percent = share[1:20], total = cumsum(share)[1:20]), "components.csv")
save(data.frame(sample = sub(".CEL.gz", "", colnames(mat), fixed = TRUE), tissue = group, PC1 = PC(1), PC2 = PC(2), PC3 = PC(3), PC4 = PC(4)), "map.csv")
write.csv(data.frame(what = c("lost with 95 components", "2 equal columns", "25 equal columns", "component 1 of the tissues", "component 2 of the tissues", "correlation of the distances"),
                     value = c(lost, two[1]^2 / sum(two^2), many[1]^2 / sum(many^2), explained[1:2], cor(d, flat))), "answers.csv", row.names = FALSE)
cat("saved components.csv map.csv answers.csv\n")
