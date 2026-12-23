# The course's own code (batch/confounding.Rmd and batch/eda_with_pca.Rmd), each figure saved, and the tables the other programs write.
suppressMessages({ library(rafalib); library(Biobase); library(genefilter); library(RColorBrewer) })
picture <- function(file, plot, w = 5.25, h = 5.25) { if (grepl("png$", file)) png(file, w * 100, h * 100, res = 100) else svg(file, w, h); force(plot); invisible(dev.off()) }

# Compare admissions of men and women.
admissions <- read.csv("data/admissions.csv") # the data of the package dagdata
admissions$total <- admissions$Percent * admissions$Number / 100
index <- admissions$Gender == 1
men <- admissions[index, ]
women <- admissions[!index, ]
menYes <- sum(men$Number * men$Percent / 100)
menNo <- sum(men$Number * (1 - men$Percent / 100))
womenYes <- sum(women$Number * women$Percent / 100)
womenNo <- sum(women$Number * (1 - women$Percent / 100))
tab <- matrix(c(menYes, womenYes, menNo, womenNo), 2, 2)
chi <- chisq.test(tab)$p.val
cat(sprintf("admitted: %.1f%% of the men, %.1f%% of the women, p-value %.1e\n", menYes / sum(men$Number) * 100, womenYes / sum(women$Number) * 100, chi))

# Compare them major by major.
percent <- cbind(admissions[1:6, 3], admissions[7:12, 3])
applied <- cbind(admissions[1:6, 5], admissions[7:12, 5])
applied <- sweep(applied, 2, colSums(applied), "/") * 100
picture("easy_majors.svg", {
  mypar()
  matplot(rowMeans(percent), applied, xlab = "percent that gets in the major",
          ylab = "percent that applies to major",
          col = c("blue", "red"), cex = 1.5)
  legend("topleft", c("Male", "Female"), col = c("blue", "red"), pch = c("1", "2"), box.lty = 0)
})
CEX <- 0.5
NC <- 70
tmp <- rowSums(tab)
FNC <- round(NC * tmp[2] / tmp[1])
makematrix <- function(x, n, addx = 0, addy = 0) {
  m <- ceiling(length(x) / n)
  expand.grid(1:n + addx, addy + 1:m)[seq(along = x), ]
}
people <- function(i) {
  tot <- admissions[i, 2]
  p <- admissions[i, 3] / 100
  rep(c(0, 1), round(tot * c(1 - p, p)))
}
males <- sapply(1:6, people)
females <- sapply(7:12, people)
allmales <- Reduce(c, males)
allfemales <- Reduce(c, females)
picture("people.png", {
  mypar(1, 1)
  malepoints <- makematrix(allmales, NC)
  femalepoints <- makematrix(allfemales, FNC, NC + NC / 10)
  NR <- max(c(malepoints[, 2], femalepoints[, 2]))
  plot(0, type = "n", xlim = c(min(malepoints[, 1]), max(femalepoints[, 1])), ylim = c(0, NR), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  PCH <- LETTERS[rep(1:6, sapply(males, length))]
  o <- order(-allmales)
  points(malepoints, col = 2 - allmales[o], pch = PCH[o], cex = CEX)
  PCH <- LETTERS[rep(1:6, sapply(females, length))]
  o <- order(-allfemales)
  points(femalepoints, col = 2 - allfemales[o], pch = PCH[o], cex = CEX)
  abline(v = NC + NC / 20)
  axis(side = 3, c(NC / 2, NC + NC / 2), c("Male", "Female"), tick = FALSE)
}, 10.5, 5.25)
picture("people_by_major.png", {
  mypar()
  malepoints <- vector("list", length(males))
  femalepoints <- vector("list", length(males))
  N <- length(males)
  ADDY <- vector("numeric", N + 1)
  for (i in 1:N) {
    malepoints[[i]] <- makematrix(males[[i]], NC, 0, ADDY[i])
    femalepoints[[i]] <- makematrix(females[[i]], FNC, NC + NC / 10, ADDY[i])
    ADDY[i + 1] <- max(malepoints[[i]][, 2], femalepoints[[i]][, 2]) + 1
  }
  plot(0, type = "n",
       xlim = c(min(sapply(malepoints, function(x) min(x[, 1]))), max(sapply(femalepoints, function(x) max(x[, 1])))),
       ylim = c(0, max(sapply(femalepoints, function(x) max(x[, 2])))), xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  for (i in 1:N) {
    points(malepoints[[i]], col = 2 + sort(-males[[i]]), pch = LETTERS[i], cex = CEX)
    points(femalepoints[[i]], col = 2 + sort(-females[[i]]), pch = LETTERS[i], cex = CEX)
    if (i > 1) abline(h = ADDY[i])
  }
  abline(v = NC + NC / 20)
  axis(side = 3, c(NC / 2, NC + FNC / 2), c("Male", "Female"), tick = FALSE)
  axis(side = 2, ADDY[-1] / 2 + ADDY[-length(ADDY)] / 2, LETTERS[1:N], tick = FALSE, las = 1)
}, 10.5, 5.25)
picture("by_major.svg", {
  mypar()
  matplot(1:6, percent, xaxt = "n", xlab = "major", ylab = "percent", col = c("blue", "red"), cex = 1.5)
  axis(1, 1:6, LETTERS[1:6])
  legend("topright", c("Male", "Female"), col = c("blue", "red"), pch = c("1", "2"), box.lty = 0)
})
cat(sprintf("men less women, mean of the six majors: %.1f%%\n", mean(percent[, 1] - percent[, 2])))

# Compare two groups of people, and two years.
load("data/GSE5859.rda") # the data of the package GSE5859
geneExpression <- exprs(e)
sampleInfo <- pData(e)
year <- factor(format(sampleInfo$date, "%y"))
eth <- sampleInfo$ethnicity
print(table(year, eth))
out <- grep("AFFX", rownames(geneExpression))
ind <- which(eth %in% c("CEU", "ASN"))
res1 <- rowttests(geneExpression[-out, ind], droplevels(eth[ind]))
ind <- which(year %in% c("02", "03") & eth == "CEU")
res2 <- rowttests(geneExpression[-out, ind], droplevels(year[ind]))
picture("volcanoes.png", {
  XLIM <- max(abs(c(res1$dm, res2$dm))) * c(-1, 1)
  YLIM <- range(-log10(c(res1$p, res2$p)))
  mypar(1, 2)
  plot(res1$dm, -log10(res1$p), xlim = XLIM, ylim = YLIM,
       xlab = "Effect size", ylab = "-log10(p-value)", main = "Populations")
  plot(res2$dm, -log10(res2$p), xlim = XLIM, ylim = YLIM,
       xlab = "Effect size", ylab = "-log10(p-value)", main = "2003 v 2002")
}, 10.5, 5.25)
sure <- c(sum(p.adjust(res1$p, "bonferroni") < 0.05), sum(p.adjust(res2$p, "bonferroni") < 0.05))
cat(sprintf("%d genes; after Bonferroni's correction %d differ between the populations, %d between the years\n", nrow(res1), sure[1], sure[2]))

# Clean the samples and find their sex.
cors <- cor(exprs(e))
Pairs <- which(abs(cors) > 0.9999, arr.ind = TRUE)
out <- Pairs[which(Pairs[, 1] < Pairs[, 2]), , drop = FALSE]
cat(sprintf("samples %d and %d are the same\n", out[1], out[2]))
if (length(out[, 2]) > 0) e <- e[, -out[2]]
e <- e[-grep("AFFX", featureNames(e)), ]
y <- exprs(e) - rowMeans(exprs(e))
dates <- pData(e)$date
eth <- pData(e)$ethnicity
# The course takes the chromosomes from two annotation packages; the table of the package GSE5859Subset has them too.
load("data/GSE5859Subset.rda")
chr <- geneAnnotation$CHR[match(featureNames(e), geneAnnotation$PROBEID)]
chryexp <- colMeans(y[which(chr == "chrY"), ])
picture("sex.svg", { mypar(); hist(chryexp) })
sex <- factor(ifelse(chryexp < 0, "F", "M"))
cat(sprintf("%d genes on chromosome Y; %d women and %d men\n", sum(chr == "chrY", na.rm = TRUE), sum(sex == "F"), sum(sex == "M")))

# Look at all samples at once.
s <- svd(y)
# The sign of a component means nothing: here its first sample is positive.
v <- apply(s$v, 2, function(v) v * sign(v[1]))
n <- ncol(y)
picture("correlations.svg", {
  mypar()
  cols <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
  image(1:n, 1:n, cor(y), xlab = "samples", ylab = "samples", col = cols, zlim = c(-1, 1), useRaster = TRUE)
})
set.seed(1)
y0 <- matrix(rnorm(nrow(y) * ncol(y)), nrow(y), ncol(y))
d0 <- svd(y0)$d
picture("explained_null.svg", { mypar(); plot(d0^2 / sum(d0^2), ylim = c(0, .25)) })
explained <- s$d^2 / sum(s$d^2)
picture("explained.svg", { mypar(); plot(explained) })
above <- which(explained <= max(d0^2 / sum(d0^2)))[1] - 1
cat(sprintf("the first component holds %.1f%%, of independent data %.2f%%; %d components lie above that\n", explained[1] * 100, d0[1]^2 / sum(d0^2) * 100, above))
components <- function(file, groups) picture(file, {
  mypar()
  plot(v[, 1], v[, 2], col = as.numeric(groups), pch = 16, xlab = "PC1", ylab = "PC2")
  legend("bottomleft", levels(groups), col = seq(along = levels(groups)), pch = 16)
})
components("map_populations.svg", eth)
year <- factor(format(dates, "%y"))
components("map_years.svg", year)

# Ask which components follow the month.
month <- format(dates, "%y%m")
variable <- as.numeric(month)
picture("months.png", {
  mypar(2, 2)
  for (i in 1:4) {
    boxplot(split(v[, i], variable), las = 2, range = 0)
    stripchart(split(v[, i], variable), add = TRUE, vertical = TRUE, pch = 1, cex = .5, col = 1)
  }
}, 10.5, 7.5)
corr <- sapply(1:ncol(s$v), function(i) summary(lm(s$v[, i] ~ as.factor(month)))$adj.r.squared)
picture("month_r2.svg", { mypar(); plot(seq(along = corr), corr, xlab = "PC") })
Fstats <- sapply(1:ncol(s$v), function(i) summary(aov(lm(s$v[, i] ~ as.factor(month))))[[1]][1, 4])
p <- length(unique(month))
picture("month_f.svg", {
  mypar()
  plot(seq(along = Fstats), sqrt(Fstats))
  abline(h = sqrt(qf(0.995, p - 1, ncol(s$v) - 1)))
})
# The last component is empty, since every gene was centred: what is left there is rounding.
limit <- qf(0.995, p - 1, n - p)
cat(sprintf("%d months; they explain %.0f%% of the first component; %d of %d components follow the month\n", p, corr[1] * 100, sum(Fstats[-n] > limit), n - 1))

# Save the results.
save <- function(t, file) write.csv(t, file, row.names = FALSE, quote = FALSE)
save(data.frame(major = LETTERS[1:6], men = percent[, 1], women = percent[, 2], men_applied = applied[, 1], women_applied = applied[, 2]), "majors.csv")
save(data.frame(component = 1:20, explained = explained[1:20], independent = (d0^2 / sum(d0^2))[1:20], r2 = corr[1:20], f = Fstats[1:20]), "components.csv")
save(data.frame(sample = sub(".CEL.gz", "", colnames(exprs(e)), fixed = TRUE), year = paste0("20", year), population = eth, sex = sex, chrY = chryexp, PC1 = v[, 1], PC2 = v[, 2]), "samples.csv")
save(data.frame(what = c("p-value of admission", "genes between populations", "genes between years", "components that follow the month", "limit of F"),
                value = c(chi, sure, sum(Fstats[-n] > limit), limit)), "answers.csv")
cat("saved majors.csv components.csv samples.csv answers.csv\n")
