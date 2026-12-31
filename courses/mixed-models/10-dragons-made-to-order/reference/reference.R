# The lesson in R, written by us: the lme4 package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(lme4)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# What does a study look like before it exists?
mountains <- 5
caves <- 7
dragons <- 30
researchers <- 6
base <- 70
by_wing <- 0.5
metallic <- 12
noise <- 10
sd_mountain <- c(8, 0.8, 8)
sd_cave <- 9
sd_researcher <- 10

# How does a computer roll dice?
state <- 20
dice <- function() {
  state <<- (16807 * state) %% 2147483647
  state / 2147483647
}
for (i in 1:10) dice()
normal <- function(sd) qnorm(dice()) * sd
print(sapply(1:5, function(i) normal(1)))

# How can a mountain differ in three ways at once?
correlation <- matrix(c(1, 0.8, 0.4, 0.8, 1, 0.6, 0.4, 0.6, 1), 3)
part <- t(chol(correlation))
one_mountain <- function() as.vector(sd_mountain * (part %*% c(normal(1), normal(1), normal(1))))
many <- t(sapply(1:5000, function(i) one_mountain()))
recipe <- data.frame(
  what = c("sd of the heights", "sd of the slopes", "sd of the effect of scales", "correlation of height and slope", "correlation of height and scales", "correlation of slope and scales"),
  wanted = c(8, 0.8, 8, 0.8, 0.4, 0.6),
  made = c(apply(many, 2, sd), cor(many)[lower.tri(correlation)])
)
print(recipe)
write.csv(recipe, "recipe.csv", row.names = FALSE)

# How is a dragon made?
of_mountain <- t(sapply(1:mountains, function(i) one_mountain()))
of_cave <- sapply(1:(mountains * caves), function(i) normal(sd_cave))
of_researcher <- sapply(1:researchers, function(i) normal(sd_researcher))
made <- do.call(rbind, lapply(seq_len(mountains * caves * dragons), function(i) {
  cave <- (i - 1) %/% dragons
  m <- cave %/% caves + 1
  shiny <- cave %% 2
  who <- floor(dice() * researchers) + 1
  wingspan <- round(13 + dice() * 83)
  expected <- base + of_mountain[m, 1] + of_cave[cave + 1] + of_researcher[who] + (by_wing + of_mountain[m, 2]) * wingspan + (metallic + of_mountain[m, 3]) * shiny
  data.frame(dragon = i, intelligence = round(expected + normal(noise)), wingspan = wingspan, scales = c("chromatic", "metallic")[shiny + 1], mountain = LETTERS[m], cave = paste0("c", cave + 1), researcher = c("AP", "RS", "LO", "CN", "YW", "KH")[who])
}))
print(head(made, 10))
write.csv(head(made, 100), "dragons.csv", row.names = FALSE)

# Do they look as planned?
draw(ggplot(made, aes(wingspan, intelligence, colour = scales)) + geom_point(alpha = 0.5) + facet_wrap(~mountain), "dragons.svg", 6.4, 4)

# Does the model find what we put in?
patient <- lmerControl(optimizer = "bobyqa", optCtrl = list(rhoend = 1e-9))
model <- lmer(intelligence ~ wingspan + scales + (1 + wingspan + scales | mountain) + (1 | cave) + (1 | researcher), made, control = patient)
print(summary(model))
v <- as.data.frame(VarCorr(model))
sd_of <- function(group, effect) v$sdcor[v$grp == group & v$var1 %in% effect & is.na(v$var2)]
found <- data.frame(
  what = c("average", "wingspan", "metallic scales", "sd of mountains", "sd of slopes", "sd of the effect of scales", "sd of caves", "sd of researchers", "sd of dragons"),
  put_in = c(base, by_wing, metallic, sd_mountain, sd_cave, sd_researcher, noise),
  found = c(fixef(model), sd_of("mountain", "(Intercept)"), sd_of("mountain", "wingspan"), sd_of("mountain", "scalesmetallic"), sd_of("cave", "(Intercept)"), sd_of("researcher", "(Intercept)"), sigma(model))
)
print(found)
write.csv(found, "found.csv", row.names = FALSE)

# How many mountains does a study need?
study <- function(n, effect) {
  rows <- do.call(rbind, lapply(seq_len(n), function(m) {
    own <- one_mountain()
    do.call(rbind, lapply(0:3, function(c) {
      cave <- normal(sd_cave)
      shiny <- c %% 2
      noises <- sapply(1:5, function(d) normal(noise))
      data.frame(intelligence = base + own[1] + cave + (effect + own[3]) * shiny + noises, scales = c("chromatic", "metallic")[shiny + 1], mountain = paste0("m", m), cave = paste0("m", m, "c", c))
    }))
  }))
  fit <- suppressWarnings(suppressMessages(lmer(intelligence ~ scales + (1 + scales | mountain) + (1 | cave), rows, control = patient)))
  abs(coef(summary(fit))[2, "t value"]) > qt(0.975, n - 1)
}
power <- data.frame(mountains = c(4, 8, 16))
power$dragons <- 20 * power$mountains
power$found <- sapply(power$mountains, function(n) sum(sapply(1:100, function(i) study(n, metallic))))
print(power)
write.csv(power, "power.csv", row.names = FALSE)
draw(ggplot(power, aes(mountains, found)) + geom_line() + geom_point() + labs(y = "studies in 100 that find the effect"), "power.svg")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
