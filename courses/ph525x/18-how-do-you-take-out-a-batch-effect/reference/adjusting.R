# The course's own code (batch/adjusting_with_linear_models.Rmd and batch/adjusting_with_factor_analysis.Rmd),
# each figure saved, and the tables the other programs write.
suppressMessages({ library(rafalib); library(RColorBrewer); library(genefilter); library(qvalue); library(limma); library(sva) })
picture <- function(file, plot, w = 10.5, h = 5.25) { if (grepl("png$", file)) png(file, w * 100, h * 100, res = 100) else svg(file, w, h); force(plot); invisible(dev.off()) }

# Look at the genes, the sexes and the months.
load("data/GSE5859Subset.rda") # the data of the package GSE5859Subset
month <- format(sampleInfo$date, "%m")
sex <- sampleInfo$group
batch <- factor(month)
chr <- geneAnnotation$CHR
print(table(sex, month))
tt <- rowttests(geneExpression, batch)
ind1 <- which(chr == "chrY") ## real differences
ind2 <- setdiff(c(order(tt$dm)[1:25], order(-tt$dm)[1:25]), ind1)
set.seed(1)
ind0 <- setdiff(sample(seq(along = tt$dm), 50), c(ind2, ind1))
geneindex <- c(ind2, ind0, ind1)
mat <- geneExpression[geneindex, ]
mat <- mat - rowMeans(mat)
icolors <- colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(100)
picture("genes.svg", {
  mypar(1, 1)
  image(1:24, 1:nrow(mat), t(mat), xaxt = "n", yaxt = "n", col = icolors, xlab = "", ylab = "")
  axis(3, 1:24, rep(c("F", "M"), each = 12), cex.axis = 0.5)
  axis(1, 1:24, month, cex.axis = 0.5)
}, 7, 5)
cat(sprintf("the picture shows %d genes: %d that follow the month, %d at random, %d of chromosome Y\n", length(geneindex), length(ind2), length(ind0), length(ind1)))

# Test every gene as if nothing were wrong.
kept <- list()
report <- function(name, res, file, line = TRUE) {
  qvals <- qvalue(res$p.value)$qvalue
  index <- which(qvals < 0.1)
  picture(file, {
    mypar(1, 2)
    hist(res$p.value[which(!chr %in% c("chrX", "chrY"))], main = "", ylim = c(0, 1300))
    plot(res$dm, -log10(res$p.value))
    points(res$dm[which(chr == "chrX")], -log10(res$p.value[which(chr == "chrX")]), col = 1, pch = 16)
    points(res$dm[which(chr == "chrY")], -log10(res$p.value[which(chr == "chrY")]), col = 2, pch = 16)
    legend("bottomright", c("chrX", "chrY"), col = 1:2, pch = 16)
    if (line) abline(h = -log10(max(res$p.value[index])))
  })
  found <- c(length(index), sum(chr[index] == "chrY", na.rm = TRUE), sum(chr[index] == "chrX", na.rm = TRUE))
  autosomal <- res$p.value[which(!chr %in% c("chrX", "chrY"))]
  cat(sprintf("%s: %d genes with a q-value below 0.1, %d on chromosome Y, %d on X; autosomal p-values below 0.05: %.1f%%\n", name, found[1], found[2], found[3], mean(autosomal < 0.05) * 100))
  kept[[name]] <<- list(found = found, low = mean(autosomal < 0.05), p = res$p.value)
}
report("t-test", rowttests(geneExpression, as.factor(sampleInfo$group)), "ttest.png")

# Put the month into the model.
X <- model.matrix(~ sex + batch)
j <- 7635
one <- summary(lm(geneExpression[j, ] ~ sex))$coef[2, ]
two <- summary(lm(geneExpression[j, ] ~ sex + batch))$coef[2, ]
cat(sprintf("gene %d: difference %.3f with p-value %.4f; with the month in the model %.3f with p-value %.4f\n", j, one[1], one[4], two[1], two[4]))
fit <- lmFit(geneExpression, X)
ses <- fit$stdev.unscaled[, 2] * fit$sigma
ttest <- fit$coef[, 2] / ses
report("month in the model", data.frame(dm = fit$coef[, 2], p.value = 2 * pt(-abs(ttest), fit$df.residual)), "month.png")

# Take the month out with ComBat.
mod <- model.matrix(~sex)
cleandat <- suppressMessages(ComBat(geneExpression, batch, mod))
report("ComBat", rowttests(cleandat, factor(sex)), "combat.png")

# Look for what else differs.
y <- geneExpression - rowMeans(geneExpression)
picture("genes_and_samples.svg", {
  mypar(1, 2)
  image(t(mat), xaxt = "n", yaxt = "n", col = icolors)
  image(1:ncol(y), 1:ncol(y), cor(y), col = icolors, zlim = c(-1, 1), xaxt = "n", xlab = "", yaxt = "n", ylab = "")
  axis(2, 1:ncol(y), sex, las = 2)
  axis(1, 1:ncol(y), sex, las = 2)
})
times <- sampleInfo$date
o <- order(times)
picture("dates.svg", {
  mypar(1, 1)
  plot(times[o], pch = 21, bg = as.numeric(batch)[o], ylab = "Date")
}, 7, 5)
s <- svd(y)
# The sign of a component means nothing: here its first sample is positive.
v <- apply(s$v, 2, function(v) v * sign(v[1]))
picture("first_component.svg", {
  mypar(1, 1)
  plot(v[o, 1], pch = 21, cex = 1.25, bg = as.numeric(batch)[o], ylab = "First PC", xlab = "Date order")
  legend("topleft", c("Month 1", "Month 2"), col = 1:2, pch = 16, box.lwd = 0)
}, 7, 5)
explained <- s$d^2 / sum(s$d^2)
picture("explained.svg", {
  mypar(1, 1)
  plot(explained, ylab = "% variance explained", xlab = "Principal component")
}, 7, 5)
picture("days.svg", {
  mypar(3, 4)
  for (i in 1:12) boxplot(split(v[, i], gsub("2005-", "", times)))
}, 10.5, 10.5)
cat(sprintf("%d days; the first component holds %.1f%% of the variability, the first four %.1f%%\n", length(unique(times)), explained[1] * 100, sum(explained[1:4]) * 100))

# Take the first components out.
D <- s$d
D[1:4] <- 0
cleandat <- sweep(s$u, 2, D, "*") %*% t(s$v)
report("without four components", rowttests(cleandat, factor(sex)), "components_out.png", line = FALSE)

# Estimate the hidden variables beside the sex.
cind <- order(as.Date(sampleInfo$date))
dates <- gsub("2005-", "", sampleInfo$date)
picture("iterations.png", {
  weights <- rep(1, nrow(y))
  par(mar = c(4.1, 2.1, 3.5, 2.1), mgp = c(1.5, 0.5, 0))
  layout(matrix(c(1:6), nrow = 2, byrow = TRUE), widths = c(5, 1.5, 5))
  for (b in 1:2) {
    image(1:ncol(mat), 1:nrow(mat), t(mat[, cind] * weights[geneindex]), xaxt = "n", yaxt = "n", col = icolors, xlab = "", ylab = "")
    axis(side = 1, seq(along = dates), dates[cind], las = 2)
    abline(v = 12.5)
    invisible(capture.output(svafit <- sva(y, mod, B = b, n.sv = 5)))
    weights <- svafit$pprob.gam * (1 - svafit$pprob.b)
    surrogate <- svd(y * weights)$v[, 1] # Weighted SVD
    surrogate <- surrogate * sign(surrogate[1])
    image(matrix(weights[geneindex], nrow = 1), xaxt = "n", yaxt = "n", col = brewer.pal(9, "Blues"))
    plot(surrogate[cind], bg = sex[cind] + 1, pch = 21, xlab = "", xaxt = "n", ylab = "Surrogate variable", ylim = c(-.5, .5), cex = 1.5)
    axis(side = 1, seq(along = dates), dates[cind], las = 2)
    abline(v = 12.5)
    text(1, 0.5, "June")
    text(13.5, 0.5, "Oct")
    legend("bottomright", c("0", "1"), col = c(1, 2), pch = 16)
    cat(sprintf("after %d: a weight above one half for %d genes, for %d of the %d on chromosome Y\n", b, sum(weights > 0.5), sum(weights[ind1] > 0.5), length(ind1)))
  }
}, 10.5, 10.5)
set.seed(1)
invisible(capture.output(svafit <- sva(geneExpression, mod)))
sv <- apply(svafit$sv, 2, function(v) v * sign(v[1]))
cat(sprintf("%d surrogate variables\n", svafit$n.sv))
svaX <- model.matrix(~ sex + sv)
lmfit <- lmFit(geneExpression, svaX)
# The course's own statistic, which leaves the correlation with the surrogate variables out of the standard error:
tt <- lmfit$coef[, 2] * sqrt(lmfit$df.residual) / (2 * lmfit$sigma)
report("SVA as in the course", data.frame(dm = -lmfit$coef[, 2], p.value = 2 * (1 - pt(abs(tt), lmfit$df.residual[1]))), "sva_course.png")
tt <- lmfit$coef[, 2] / (lmfit$stdev.unscaled[, 2] * lmfit$sigma)
report("SVA", data.frame(dm = -lmfit$coef[, 2], p.value = 2 * pt(-abs(tt), lmfit$df.residual)), "sva.png")
picture("sources.png", {
  Batch <- lmfit$coef[geneindex, 3:7] %*% t(svaX[, 3:7])
  Signal <- lmfit$coef[geneindex, 1:2] %*% t(svaX[, 1:2])
  error <- geneExpression[geneindex, ] - Signal - Batch
  ## demean for plot
  Signal <- Signal - rowMeans(Signal)
  mat <- geneExpression[geneindex, ] - rowMeans(geneExpression[geneindex, ])
  mypar(1, 4, mar = c(2.75, 4.5, 2.6, 1.1))
  image(t(mat), col = icolors, zlim = c(-5, 5), xaxt = "n", yaxt = "n")
  image(t(Signal), col = icolors, zlim = c(-5, 5), xaxt = "n", yaxt = "n")
  image(t(Batch), col = icolors, zlim = c(-5, 5), xaxt = "n", yaxt = "n")
  image(t(error), col = icolors, zlim = c(-5, 5), xaxt = "n", yaxt = "n")
})

# Save the results.
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)
save(data.frame(way = names(kept), genes = sapply(kept, function(k) k$found[1]), chrY = sapply(kept, function(k) k$found[2]), chrX = sapply(kept, function(k) k$found[3]), low = sapply(kept, function(k) k$low)), "ways.csv")
save(data.frame(probe = rownames(geneExpression)[ind1], ttest = kept[["t-test"]]$p[ind1], month = kept[["month in the model"]]$p[ind1], combat = kept[["ComBat"]]$p[ind1], sva = kept[["SVA"]]$p[ind1]), "chrY.csv")
save(data.frame(sample = sub(".CEL.gz", "", colnames(geneExpression), fixed = TRUE), date = times, sex = ifelse(sex == 1, "F", "M"), PC1 = v[, 1], setNames(data.frame(sv), paste0("SV", 1:ncol(sv)))), "samples.csv")
cat("saved ways.csv chrY.csv samples.csv\n")
