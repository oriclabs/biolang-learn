# The lesson in base R: the die, the distributions, the conditional probabilities and the plots of
# the book's chapter on probability, with the tables the other programs write. The code is ours.
# Run from the lesson's folder, with data/ beside it.
blue <- "#569BBD"; red <- "#F05133"; green <- "#4C721D"; pale <- "#C6DEE9"; grey <- "#D9D9D9"
draw <- function(file, plot, width = 6, height = 3.2, margins = c(4.5, 4.5, 1, 1)) {
  svg(file, width = width, height = height)
  par(mar = margins)
  force(plot)
  invisible(dev.off())
}
# A square of tiles with a label in each; row 1 is at the top.
tiles <- function(file, fills, labels, columns, rows, xlab, ylab, width, height) {
  draw(file, {
    n <- length(rows); m <- length(columns)
    plot(NULL, xlim = c(0.5, m + 0.5), ylim = c(0.5, n + 0.5), axes = FALSE, xlab = xlab, ylab = ylab)
    x <- rep(seq_len(m), each = n); y <- rep(rev(seq_len(n)), m)
    rect(x - 0.5, y - 0.5, x + 0.5, y + 0.5, col = fills, border = "black")
    text(x, y, labels)
    axis(1, seq_len(m), columns, tick = FALSE); axis(2, rev(seq_len(n)), rows, tick = FALSE, las = 1)
  }, width = width, height = height)
}
# A tree: branches from (level - 1, from) to (level, y), each with its probability and the name of its end.
tree <- function(file, branches, titles, root, height) {
  draw(file, {
    plot(NULL, xlim = c(-0.3, length(titles) - 0.6), ylim = c(-0.06, 1.12), axes = FALSE, xlab = "", ylab = "")
    with(branches, {
      segments(level - 0.72, from, level - 0.28, y, col = colour)
      text(level - 0.5, (from + y) / 2, p, pos = 3, offset = 0.2, cex = 0.8)
      text(level, y, label, cex = 0.9)
    })
    text(0, 0.5, root, cex = 0.9)
    text(seq_along(titles) - 1, 1.08, titles)
  }, width = 7.2, height = height, margins = c(0.5, 0.5, 0.5, 0.5))
}

# Roll a die 100,000 times.
# A small random number generator (Lehmer's, 1951), the same in every language, so that all roll alike.
seeds <- Reduce(function(seed, i) (seed * 48271) %% 2147483647, seq_len(100000), 51, accumulate = TRUE)[-1]
rolls <- floor(seeds * 6 / 2147483647) + 1
ones <- cumsum(rolls == 1)
convergence <- data.frame(rolls = as.integer(10^(1:5)))
convergence$ones <- ones[convergence$rolls]
convergence$proportion <- convergence$ones / convergence$rolls
with(convergence, cat(sprintf("after %d rolls: %d ones, %.4f\n", rolls, ones, proportion), sep = ""))
shown <- c(1:100, seq(102, 500, 2), seq(510, 1500, 10), seq(1550, 10000, 50), seq(10100, 25000, 100), seq(25250, 100000, 250))
draw("die_proportion.svg", {
  plot(shown, ones[shown] / shown, log = "x", type = "l", col = blue, xlab = "Number of rolls", ylab = "Proportion of ones")
  abline(h = 1 / 6, lty = 2)
})

# Add the probabilities of events.
faces <- 1:6
events <- data.frame(event = c("A: 1 or 2", "B: 4 or 6", "D: 2 or 3", "A or B", "A or D", "not D"),
                     # Every face is equally likely, so an event's probability is its share of the faces.
                     probability = c(mean(faces %in% 1:2), mean(faces %in% c(4, 6)), mean(faces %in% 2:3), mean(faces %in% c(1, 2, 4, 6)), mean(faces %in% 1:3), mean(!faces %in% 2:3)))
with(events, cat(sprintf("P(%s) = %.3f\n", event, probability), sep = ""))
drawn <- list(A = 1:2, B = c(4, 6), D = 2:3, "not D" = c(1, 4, 5, 6))
member <- t(sapply(drawn, function(e) faces %in% e))
tiles("die_events.svg", ifelse(member, blue, "white"), rep(faces, each = 4), faces, names(drawn), "Face of the die", "", 6, 2.8)
cards <- expand.grid(rank = c(2:10, "J", "Q", "K", "A"), suit = c("clubs", "diamonds", "hearts", "spades"))
diamond <- cards$suit == "diamonds"
face <- cards$rank %in% c("J", "Q", "K")
cat(sprintf("diamonds %d, face cards %d, either %d of 52: %.3f\n", sum(diamond), sum(face), sum(diamond | face), mean(diamond | face)))
draw("cards_venn.svg", {
  plot(NULL, xlim = c(0, 10), ylim = c(0, 6.5), axes = FALSE, xlab = "", ylab = "", asp = 1)
  symbols(c(3.8, 6.2), c(3, 3), circles = c(2.4, 2.4), inches = FALSE, add = TRUE, bg = adjustcolor(c(red, blue), 0.25), fg = c(red, blue))
  text(c(2.8, 5, 7.2), 3, c(sum(diamond & !face), sum(diamond & face), sum(face & !diamond)))
  text(c(3.4, 6.6), 6, c("Diamonds", "Face cards"))
}, width = 4.8, margins = c(0, 0, 0, 0))

# List every outcome of two dice.
total <- outer(faces, faces, "+")
sums <- data.frame(sum = 2:12, ways = as.vector(table(total)))
sums$probability <- sums$ways / 36
cat(sprintf("not 6 %.3f, at least 4 %.3f, at most 10 %.3f, below 12 %.3f\n", mean(total != 6), mean(total >= 4), mean(total <= 10), mean(total < 12)))
draw("dice_sum.svg", barplot(sums$probability, names.arg = sums$sum, space = 1, col = blue, xlab = "Sum of two dice", ylab = "Probability"))
cat(sprintf("both 1: %.4f = 1/36; three dice all 1: %.4f = 1/216\n", mean(total == 2), (1 / 6)^3))
first <- col(total)
shade <- matrix(ifelse(total == 2, blue, ifelse(first == 1, pale, grey)), 6)
tiles("two_dice.svg", shade[6:1, ], total[6:1, ], faces, 6:1, "First die", "Second die", 4, 3.8)

# Describe birth weights with a distribution.
# Births in the United States in 2010 by weight, from table 23 of the CDC's report on that year.
births <- data.frame(grams = c("499 or less", "500-999", "1000-1499", "1500-1999", "2000-2499", "2500-2999", "3000-3499", "3500-3999", "4000-4499", "4500-4999", "5000-8165", "Not stated"),
                     babies = c(5980, 22015, 29846, 63427, 204295, 744181, 1566755, 1055004, 262997, 36706, 4216, 3964))
births$probability <- births$babies / sum(births$babies)
cat(sprintf("%.0f births; P(2500 to 4999 g) %.3f, P(under 1000 g) %.4f\n", sum(births$babies), sum(births$probability[6:10]), sum(births$probability[1:2])))
draw("birth_weights.svg", barplot(births$probability, names.arg = births$grams, cex.names = 0.75, col = blue, xlab = "Birth weight (g)", ylab = "Probability"), width = 11)

# Measure areas under a density curve.
heights <- new.env()
load("data/fdicHistograms.rda", envir = heights)
# Bins of 0.5 cm, gathered into bins of 2.5 cm.
edges <- seq(115, 210, 2.5)
bin <- cut(heights$br[-1] - 0.25, edges, right = FALSE)
adults <- as.vector(tapply(heights$counts, bin, sum))
adults[is.na(adults)] <- 0
density <- adults / sum(adults) / 2.5
tall <- edges[-1] > 180 & edges[-1] <= 185
cat(sprintf("%d adults; 180 to 185 cm: %s = %.4f\n", as.integer(sum(heights$counts)), paste(adults[tall], collapse = " + "), sum(adults[tall]) / sum(adults)))
curve_x <- heights$dens$x; curve_y <- heights$dens$y
within <- curve_x > 180 & curve_x < 185
part_x <- c(180, curve_x[within], 185)
part_y <- approx(curve_x, curve_y, part_x)$y
# The area under the curve between two heights, in thin trapezoids.
area <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
tall_share <- area(part_x, part_y)
cat(sprintf("area under the curve: all %.3f, 180 to 185 cm %.4f, elsewhere %.4f\n", area(curve_x, curve_y), tall_share, 1 - tall_share))
cat(sprintf("three adults all between 180 and 185 cm %.4f, none of them %.3f\n", tall_share^3, (1 - tall_share)^3))
binned <- function(values, fills, ylab) {
  plot(NULL, xlim = range(edges), ylim = c(0, max(values)), xlab = "Height (cm)", ylab = ylab, bty = "n")
  rect(edges[-39], 0, edges[-1], values, col = fills, border = "white")
}
draw("heights_density.svg", { binned(density, pale, "Density"); lines(curve_x, curve_y, lwd = 2) }, 5.6, 3.4)
draw("heights_histogram_shaded.svg", binned(adults, ifelse(tall, blue, pale), "Adults"), 5.6, 3.4)
draw("heights_density_shaded.svg", {
  plot(curve_x, curve_y, type = "n", xlab = "Height (cm)", ylab = "Density")
  polygon(curve_x, curve_y, col = pale, border = NA)
  polygon(c(180, part_x, 185), c(0, part_y, 0), col = blue, border = NA)
  lines(curve_x, curve_y, lwd = 2)
}, 5.6, 3.4)

# Multiply independent events.
cat(sprintf("150 drug tests, at least one false positive: %.3f; two tests both wrong: %.6f\n", 1 - (1 - 0.012)^150, 0.012 * 0.008))
# A child gets one of the mother's two copies and, independently, one of the father's.
cross <- function(mother, father) outer(mother, father, function(m, f) paste(pmin(match(m, c("+", "-", "A", "B")), match(f, c("+", "-", "A", "B"))), pmax(match(m, c("+", "-", "A", "B")), match(f, c("+", "-", "A", "B")))))
carriers <- cross(c("+", "-"), c("+", "-"))
affected_father <- cross(c("+", "-"), c("-", "-"))
cat(sprintf("two CF carriers: affected %s, carrier %s; affected father, carrier mother: %s\n", mean(carriers == "2 2"), mean(carriers == "1 2"), format(mean(affected_father == "2 2"))))
ab <- cross(c("A", "B"), c("A", "B"))
cat(sprintf("two AB parents: group A %s, two children with group A %s\n", mean(ab == "3 3"), mean(ab == "3 3")^2))
cat(sprintf("hearts and ace %.4f, ace of hearts %.4f: independent\n", 1 / 4 * 1 / 13, 1 / 52))
tiles("cf_inheritance.svg", c(grey, grey, grey, blue), c("+ +", "+ -", "+ -", "- -"), c("+", "-"), c("+", "-"), "Copy from the father", "Copy from the mother", 3.8, 3.4)
tiles("abo_inheritance.svg", c(blue, grey, grey, grey), c("A A", "A B", "A B", "B B"), c("A", "B"), c("A", "B"), "Allele from the father", "Allele from the mother", 3.8, 3.4)

# Condition on age.
# Thousands of people in the United States in 2012, as the book gives them.
by_age <- data.frame(age = c("under 20", "20 to 44", "45 to 64", "over 64"), diabetes = c(200, 4300, 13400, 11200), none = c(86664, 98724, 68526, 30306))
everyone <- sum(by_age$diabetes, by_age$none)
by_age$joint <- by_age$diabetes / everyone
by_age$marginal <- (by_age$diabetes + by_age$none) / everyone
by_age$given_age <- by_age$joint / by_age$marginal
by_age$given_diabetes <- by_age$diabetes / sum(by_age$diabetes)
cat(sprintf("P(diabetes) %.3f\n", sum(by_age$joint)))
with(by_age, cat(sprintf("%s: P(age and diabetes) %.3f, P(age) %.3f, P(diabetes | age) %.3f, P(age | diabetes) %.3f\n", age, joint, marginal, given_age, given_diabetes), sep = ""))
cat(sprintf("P(20 or older | diabetes) %.3f\n", 1 - by_age$given_diabetes[1]))
cat(sprintf("P(hypertension and male) %.3f, if independent %.3f\n", 0.18 * 0.5, 0.15 * 0.5))

# Turn a test around with Bayes' theorem.
tests <- data.frame(test = c("mammogram", "trisomy 21"), prevalence = c(0.0035, 1 / 800), sensitivity = c(0.89, 0.98), specificity = c(0.93, 0.995))
tests$ppv <- with(tests, sensitivity * prevalence / (sensitivity * prevalence + (1 - specificity) * (1 - prevalence)))
tests$npv <- with(tests, specificity * (1 - prevalence) / (specificity * (1 - prevalence) + (1 - sensitivity) * prevalence))
with(tests, cat(sprintf("%s: PPV %.4f, NPV %.6f\n", test, ppv, npv), sep = ""))
women <- 100000; ill <- women * 0.0035
true_positive <- ill * 0.89; false_positive <- (women - ill) * 0.07
cat(sprintf("of %.0f women %.1f true and %.1f false positives: %.4f\n", women, true_positive, false_positive, true_positive / (true_positive + false_positive)))
plain <- "#555555"
tree("mammogram_tree.svg", data.frame(level = c(1, 1, 2, 2, 2, 2), from = c(0.5, 0.5, 0.75, 0.75, 0.25, 0.25), y = c(0.75, 0.25, 0.9, 0.6, 0.4, 0.1), p = c(0.0035, 0.9965, 0.89, 0.11, 0.07, 0.93),
  label = c("cancer", "no cancer", "positive 0.00312", "negative 0.00038", "positive 0.06976", "negative 0.92675"), colour = c(plain, plain, green, plain, green, plain)),
  c("", "Cancer status", "Mammogram"), "Women", 3.6)

# Case study: deaf and blind white cats.
# P(eyes), P(deaf | eyes) and P(blind | deaf, eyes) for 0, 1 and 2 blue eyes; a hearing cat is blind with 0.10.
share <- c(0.6, 0.3, 0.1); deaf <- c(0.19, 0.4, 0.73); blind_deaf <- c(0.2, 0.4, 0.2)
p_deaf <- sum(share * deaf)
p_deaf_blind <- sum(share * deaf * blind_deaf)
p_blind <- p_deaf_blind + 0.1 * (1 - p_deaf)
cat(sprintf("P(deaf) %.3f, P(blind | deaf) %.3f, P(blind) %.3f\n", p_deaf, p_deaf_blind / p_deaf, p_blind))
blind <- share * (deaf * blind_deaf + (1 - deaf) * 0.1)
eyes <- data.frame(blue_eyes = 0:2, share = share, given_deaf = share * deaf / p_deaf, given_hearing = share * (1 - deaf) / (1 - p_deaf), given_blind = blind / p_blind, given_seeing = (share - blind) / (1 - p_blind))
with(eyes, cat(sprintf("%d blue eyes: %.2f of all, %.3f of the deaf, %.3f of the blind, %.3f of the seeing\n", blue_eyes, share, given_deaf, given_blind, given_seeing), sep = ""))
# A tree of three levels from the probabilities of the first split, of the second within each, and of blindness.
cat_tree <- function(file, first, second, sight, names1, names2, titles, marked, colour) {
  n <- length(first); m <- ncol(second)
  end <- function(g, k, e) 1 - ((g - 1) * m * 2 + (k - 1) * 2 + e - 0.5) / (n * m * 2)
  rows <- list()
  add <- function(level, from, y, p, label, on) rows[[length(rows) + 1]] <<- data.frame(level, from, y, p, label, colour = if (on) colour else plain)
  for (g in seq_len(n)) {
    middle <- (end(g, 1, 1) + end(g, m, 2)) / 2
    add(1, 0.5, middle, sprintf("%.3f", first[g]), names1[g], any(marked[, 1] == g))
    for (k in seq_len(m)) {
      here <- (end(g, k, 1) + end(g, k, 2)) / 2
      on <- marked[, 1] == g & marked[, 2] == k
      add(2, middle, here, sprintf("%.3f", second[g, k]), names2[k], any(on))
      add(3, here, end(g, k, 1), sprintf("%.2f", sight[g, k]), "blind", any(on & marked[, 3] == 1))
      add(3, here, end(g, k, 2), sprintf("%.2f", 1 - sight[g, k]), "sees", any(on & marked[, 3] == 2))
    }
  }
  tree(file, do.call(rbind, rows), titles, "White cats", 5.6)
}
named_eyes <- c("no blue eye", "one blue eye", "two blue eyes")
sight <- cbind(blind_deaf, 0.1)
cat_tree("cat_tree_hearing.svg", c(p_deaf, 1 - p_deaf), rbind(eyes$given_deaf, eyes$given_hearing), t(sight), c("deaf", "hears"), named_eyes, c("", "Hearing", "Eyes", "Sight"), rbind(c(1, 3, 1), c(2, 3, 1)), green)
by_eyes <- function(file, marked, colour) cat_tree(file, share, cbind(deaf, 1 - deaf), sight, named_eyes, c("deaf", "hears"), c("", "Eyes", "Hearing", "Sight"), marked, colour)
by_eyes("cat_tree_eyes.svg", rbind(c(3, 1, 1), c(3, 2, 1)), green)
by_eyes("cat_tree_seeing.svg", rbind(c(2, 1, 2), c(2, 2, 2)), red)

# Save the results.
save <- function(table, file) write.csv(table, file, row.names = FALSE, quote = FALSE)
save(convergence, "die.csv")
save(events, "events.csv")
save(sums, "dice.csv")
save(births, "births.csv")
save(by_age, "diabetes.csv")
save(tests, "tests.csv")
save(eyes, "cats.csv")
cat("saved 7 tables and 15 plots\n")
