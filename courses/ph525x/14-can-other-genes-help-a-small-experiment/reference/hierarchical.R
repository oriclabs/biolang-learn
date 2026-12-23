# The course's own code (modeling/hierarchical_models.Rmd), each figure saved, and the tables the other programs write.
suppressMessages({ library(Biobase); library(genefilter); library(limma) })
picture <- function(file, plot, w = 7, h = 5) { if (grepl("png$", file)) png(file, w * 100, h * 100, res = 100) else svg(file, w, h); force(plot); invisible(dev.off()) }
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)

# Test every gene.
load("data/rma95.rda") # the data of the package SpikeInSubset
fac <- factor(rep(1:2, each = 3))
tt <- rowttests(exprs(rma95), fac)
smallp <- with(tt, p.value < .01)
spike <- rownames(rma95) %in% colnames(pData(rma95))
cols <- ifelse(spike, "dodgerblue", ifelse(smallp, "red", "black"))
cat(sprintf("%d genes, %d of them changed by the experimenters\n", nrow(tt), sum(spike)))
picture("volcano.png", {
  with(tt, plot(-dm, -log10(p.value), cex = .8, pch = 16,
                xlim = c(-1, 1), ylim = c(0, 4.5),
                xlab = "difference in means",
                col = cols))
  abline(h = 2, v = c(-.2, .2), lty = 2)
})
found <- sum(p.adjust(tt$p.value, method = "BH")[spike] < 0.05)
cat(sprintf("t-test: %d of 16 found at an FDR of 5%%, smallest p-value %.1e\n", found, min(tt$p.value)))
top <- sum(rank(tt$p.value) <= 10 & spike)
cat(sprintf("among its ten smallest p-values: %d changed, %d not\n", top, 10 - top))

# Look at the standard deviations.
tt$s <- apply(exprs(rma95), 1, function(row)
  sqrt(.5 * (var(row[1:3]) + var(row[4:6]))))
picture("deviations.png", with(tt, plot(s, -log10(p.value), cex = .8, pch = 16,
                                        log = "x", xlab = "estimate of standard deviation",
                                        col = cols)))
wrong <- which(rank(tt$p.value) <= 10 & !spike)
cat(sprintf("SD: median of all genes %.3f, of the %d false ones %.3f\n", median(tt$s), length(wrong), median(tt$s[wrong])))

# Pull the variances towards a common value.
fit <- lmFit(rma95, model.matrix(~fac))
ebfit <- eBayes(fit)
cat(sprintf("common value s0: %.4f, with the weight of %.2f degrees of freedom; each gene has 4\n", sqrt(ebfit$s2.prior), ebfit$df.prior))
n <- 40
qs <- seq(from = 0, to = .2, length = n)
idx <- sapply(seq_len(n), function(i) which(as.integer(cut(tt$s^2, qs)) == i)[1])
idx <- idx[!is.na(idx)]
picture("shrinkage.svg", {
  par(mar = c(5, 5, 2, 2))
  plot(1, 1, xlim = c(0, .21), ylim = c(0, 1), type = "n",
       xlab = "variance estimates", ylab = "", yaxt = "n")
  axis(2, at = c(.1, .9), c("before", "after"), las = 2)
  segments((tt$s^2)[idx], rep(.1, n),
           ebfit$s2.post[idx], rep(.9, n))
})
shrunk <- data.frame(gene = rownames(tt)[idx], before = tt$s[idx]^2, after = ebfit$s2.post[idx])
cat(sprintf("variance of %s: %.5f before, %.5f after\n", shrunk$gene[c(1, nrow(shrunk))], shrunk$before[c(1, nrow(shrunk))], shrunk$after[c(1, nrow(shrunk))]), sep = "")

# Test with the better variances.
limmares <- data.frame(dm = coef(fit)[, "fac2"], p.value = ebfit$p.value[, "fac2"])
picture("volcano_moderated.png", {
  with(limmares, plot(dm, -log10(p.value), cex = .8, pch = 16,
                      col = cols, xlab = "difference in means",
                      xlim = c(-1, 1), ylim = c(0, 5)))
  abline(h = 2, v = c(-.2, .2), lty = 2)
})
found2 <- sum(p.adjust(limmares$p.value, method = "BH")[spike] < 0.05)
top2 <- sum(rank(limmares$p.value) <= 10 & spike)
cat(sprintf("moderated t-test: %d of 16 found at an FDR of 5%%\n", found2))
cat(sprintf("among its ten smallest p-values: %d changed, %d not\n", top2, 10 - top2))

# Save the results.
save(data.frame(gene = rownames(tt), difference = -tt$dm, sd = tt$s, p = tt$p.value, sd_after = sqrt(ebfit$s2.post), p_after = limmares$p.value)[spike, ], "changed.csv")
save(shrunk, "shrunk.csv")
write.csv(data.frame(what = c("found by the t-test", "true among its first ten", "found by the moderated t-test", "true among its first ten, moderated", "common SD", "its degrees of freedom"),
                     value = c(found, top, found2, top2, sqrt(ebfit$s2.prior), ebfit$df.prior)), "answers.csv", row.names = FALSE)
cat("saved changed.csv shrunk.csv answers.csv\n")
