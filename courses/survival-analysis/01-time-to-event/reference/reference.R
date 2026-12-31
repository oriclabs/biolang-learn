# The lesson in R, written by us: the survival package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(survival)
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}

# What does such data look like?
stays <- read.csv("data/hospital_stays.csv")
print(head(stays))
draw(ggplot(stays, aes(time)) + geom_histogram(bins = 20) + labs(x = "days in hospital", y = "patients"), "stays.svg")

# Who left without the event?
first <- transform(head(stays, 20), patient = 1:20, seen = ifelse(discharged == 1, "discharged", "censored"))
draw(ggplot(first, aes(time, patient, colour = seen)) + geom_segment(aes(xend = 0, yend = patient)) + geom_point() + scale_colour_manual(values = c("#eb6834", "#2a78d6")) + labs(x = "days followed"), "followed.svg")
censored <- stays[stays$discharged == 0, ]
at_end <- sum(censored$time == max(stays$time))

# Why not leave them out?
kept <- stays[stays$discharged == 1, ]
known <- summary(survfit(Surv(time, discharged) ~ 1, stays))$table["median"]
ways <- data.frame(way = c("only the discharged", "censored as if discharged", "Kaplan-Meier"), median = c(median(kept$time), median(stays$time), known), mean = c(mean(kept$time), mean(stays$time), NA))
print(ways)

# Which columns does an analysis need?
summary <- data.frame(what = c("patients", "discharged", "censored", "censored at the end", "shortest time", "longest time", "median age"),
  value = c(nrow(stays), sum(stays$discharged), nrow(censored), at_end, min(stays$time), max(stays$time), median(stays$age)))
print(summary)
print(table(stays$hospital_type))
write.csv(summary, "summary.csv", row.names = FALSE)
write.csv(ways, "ways.csv", row.names = FALSE, na = "")

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
