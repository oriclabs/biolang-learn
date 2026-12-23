# The course's own code (highdim/distance.Rmd and highdim/pca_motivation.Rmd), each figure saved, and the tables the other programs write.
suppressMessages({ library(rafalib); library(MASS) })
picture <- function(file, plot, w = 5.25, h = 5.25) { if (grepl("png$", file)) png(file, w * 100, h * 100, res = 100) else svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Measure the distance between two points.
picture("triangle.svg", {
  mypar()
  plot(c(0, 1, 1), c(0, 0, 1), pch = 16, cex = 2, xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", xlim = c(-0.25, 1.25), ylim = c(-0.25, 1.25))
  lines(c(0, 1, 1, 0), c(0, 0, 1, 0))
  text(0, .2, expression(paste("(A"[x] * ",A"[y] * ")")), cex = 1.5)
  text(1, 1.2, expression(paste("(B"[x] * ",B"[y] * ")")), cex = 1.5)
  text(-0.1, 0, "A", cex = 2)
  text(1.1, 1, "B", cex = 2)
})
cat(sprintf("from (0, 0) to (1, 1): %.4f\n", sqrt((0 - 1)^2 + (0 - 1)^2)))

# Measure the distance between two samples.
load("data/tissuesGeneExpression.rda") # the data of the package tissuesGeneExpression
cat(sprintf("%d genes, %d samples of %d tissues\n", nrow(e), ncol(e), length(unique(tissue))))
x <- e[, 1]
y <- e[, 2]
z <- e[, 87]
cat(sprintf("%s to %s: %.2f; %s to %s: %.2f\n", tissue[1], tissue[2], sqrt(sum((x - y)^2)), tissue[1], tissue[87], sqrt(sum((x - z)^2))))
cat(sprintf("by matrices: %.2f and %.2f\n", sqrt(crossprod(x - y)), sqrt(crossprod(x - z))))

# Measure all distances at once.
d <- as.matrix(dist(t(e)))
cat(sprintf("%d distances; samples 1 and 2: %.2f, 1 and 87: %.2f\n", sum(upper.tri(d)), d[1, 2], d[1, 87]))
names <- sort(unique(tissue))
between <- outer(names, names, Vectorize(function(a, b) { part <- d[tissue == a, tissue == b]; if (a == b) mean(part[upper.tri(part)]) else mean(part) }))
nearest <- apply(d + diag(Inf, nrow(d)), 1, which.min)
same <- tissue[nearest] == tissue
cat(sprintf("the nearest sample is of the same tissue for %d of %d\n", sum(same), length(same)))

# Turn two measurements into one.
set.seed(1)
n <- 100
y <- t(mvrnorm(n, c(0, 0), matrix(c(1, 0.95, 0.95, 1), 2, 2)))
picture("twins.svg", {
  mypar()
  plot(y[1, ], y[2, ], xlab = "Twin 1 (standardized height)",
       ylab = "Twin 2 (standardized height)", xlim = c(-3, 3), ylim = c(-3, 3))
  points(y[1, 1:2], y[2, 1:2], col = 2, pch = 16)
})
d <- dist(t(y))
cat(sprintf("first two pairs of twins: distance %.4f\n", as.matrix(d)[1, 2]))
side_by_side <- function(z) {
  thelim <- c(-3, 3)
  mypar(1, 2)
  plot(y[1, ], y[2, ], xlab = "Twin 1 (standardized height)",
       ylab = "Twin 2 (standardized height)",
       xlim = thelim, ylim = thelim)
  points(y[1, 1:2], y[2, 1:2], col = 2, pch = 16)
  plot(z[1, ], z[2, ], xlim = thelim, ylim = thelim, xlab = "Average height", ylab = "Difference in height")
  points(z[1, 1:2], z[2, 1:2], col = 2, pch = 16)
}
z <- rbind((y[1, ] + y[2, ]) / 2, y[1, ] - y[2, ])
picture("average_difference.svg", side_by_side(z), 10.5, 5.25)
cat(sprintf("average and difference: distance %.4f\n", as.matrix(dist(t(z)))[1, 2]))

# Keep the distances with a rotation.
A <- 1 / sqrt(2) * matrix(c(1, 1, 1, -1), 2, 2)
z <- A %*% y
d2 <- dist(t(z))
picture("same_distances.png", {
  mypar(1, 1)
  plot(as.numeric(d), as.numeric(d2))
  abline(0, 1, col = 2)
})
picture("rotation.svg", side_by_side(z), 10.5, 5.25)
cat(sprintf("rotated: distance %.4f, largest change of any distance %.0e\n", as.matrix(d2)[1, 2], round(max(abs(d - d2)), 10)))

# Drop one dimension.
d3 <- dist(z[1, ])
picture("one_dimension.png", {
  mypar(1, 1)
  plot(as.numeric(d), as.numeric(d3))
  abline(0, 1)
})
cat(sprintf("one dimension: distance %.4f; correlation with the true distances %.4f\n", as.matrix(d3)[1, 2], cor(d, d3)))
kept <- sum((z[1, ] - mean(z[1, ]))^2) / sum((z - rowMeans(z))^2)
cat(sprintf("the first dimension holds %.1f%% of the variance\n", kept * 100))

# Save the results.
dimnames(between) <- list(names, names)
write.csv(data.frame(tissue = names, between), "tissues.csv", row.names = FALSE)
save(data.frame(pair = 1:10, twin1 = y[1, 1:10], twin2 = y[2, 1:10], first = z[1, 1:10], second = z[2, 1:10]), "twins.csv")
write.csv(data.frame(what = c("samples 1 and 2", "samples 1 and 87", "nearest is the same tissue", "twins 1 and 2", "twins 1 and 2 in one dimension", "correlation", "variance kept"),
                     value = c(sqrt(sum((e[, 1] - e[, 2])^2)), sqrt(sum((e[, 1] - e[, 87])^2)), sum(same), as.matrix(d)[1, 2], as.matrix(d3)[1, 2], cor(d, d3), kept)), "answers.csv", row.names = FALSE)
cat("saved tissues.csv twins.csv answers.csv\n")
