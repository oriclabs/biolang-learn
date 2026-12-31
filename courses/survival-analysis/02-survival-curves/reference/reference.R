# The lesson in R, written by us: the survival package, as in the course, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
library(survival)
library(ggplot2)
library(patchwork)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
# A fitted curve as a table, a row for each time.
steps_of <- function(s) {
  group <- if (is.null(s$strata)) "all" else rep(sub("^[^=]*=", "", names(s$strata)), s$strata)
  data.frame(group = group, time = s$time, at_risk = s$n.risk, events = s$n.event, censored = s$n.censor, survival = s$surv, std_error = s$surv * s$std.err, lower = s$lower, upper = s$upper)
}
medians <- function(s) {
  m <- summary(s)$table
  if (is.null(dim(m))) m <- t(m)
  data.frame(group = if (is.null(s$strata)) "all" else sub("^[^=]*=", "", names(s$strata)), n = m[, "records"], events = m[, "events"], median = m[, "median"], lower = m[, "0.95LCL"], upper = m[, "0.95UCL"])
}
# The curves of the groups in the column "group", with ranges, medians and what is counted below them.
curves <- function(rows, file, ylabel = "survival", xlabel = "days", events = FALSE, colours = c("#2a78d6", "#eb6834", "#1baf7a", "#eda100"), test = FALSE) {
  if (is.null(rows$group)) rows$group <- "all"
  s <- survfit(Surv(time, event) ~ group, rows)
  k <- if (is.null(s$strata)) transform(steps_of(s), group = "all") else steps_of(s)
  # Both corners of every step.
  stairs <- do.call(rbind, lapply(split(k, k$group), function(g) {
    old <- function(v) c(1, 1, rep(v, each = 2))[seq_len(2 * nrow(g) + 1)]
    data.frame(group = g$group[1], time = c(0, rep(g$time, each = 2)), survival = old(g$survival), lower = old(g$lower), upper = old(g$upper))
  }))
  half <- medians(s)
  half <- half[!is.na(half$median), ]
  p <- ggplot(stairs, aes(time, survival, colour = group)) + geom_ribbon(aes(ymin = lower, ymax = upper, fill = group), alpha = 0.15, colour = NA) + geom_line() +
    geom_point(data = k[k$censored > 0, ], shape = 3) + ylim(0, 1) + labs(x = xlabel, y = ylabel) + scale_colour_manual(values = colours, aesthetics = c("colour", "fill")) +
    geom_segment(aes(x = 0, xend = median, y = 0.5, yend = 0.5), half, colour = "grey40", linetype = "dashed") + geom_segment(aes(x = median, xend = median, y = 0, yend = 0.5), half, colour = "grey40", linetype = "dashed")
  if (test) p <- p + annotate("text", x = 0, y = 0.04, hjust = 0, label = sprintf("log-rank p = %.2g", survdiff(Surv(time, event) ~ group, rows)$pvalue))
  at <- ggplot_build(p)$layout$panel_params[[1]]$x$breaks
  at <- at[!is.na(at)]
  below <- function(count, title) {
    d <- expand.grid(time = at, group = sort(unique(rows$group)))
    d$count <- mapply(function(t, g) count(rows[rows$group == g, ], t), d$time, d$group)
    ggplot(d, aes(time, group, label = count)) + geom_text(size = 3) + labs(title = title, x = NULL, y = NULL) + coord_cartesian(xlim = c(0, max(rows$time))) + theme_minimal() + theme(panel.grid = element_blank(), axis.text.x = element_blank(), plot.title = element_text(size = 9))
  }
  parts <- list(p, below(function(d, t) sum(d$time >= t), "still followed"))
  if (events) parts <- c(parts, list(below(function(d, t) sum(d$time <= t & d$event == 1), "with the event so far")))
  draw(wrap_plots(parts, ncol = 1, heights = c(5, rep(1, length(parts) - 1))), file, 5.6, 4.4)
}
remaining <- "probability of remaining in hospital"

# How is the curve computed?
stays <- read.csv("data/hospital_stays.csv")
stays$event <- stays$discharged
print(head(steps_of(survfit(Surv(time, discharged) ~ 1, stays))))
curves(stays, "stay.svg", remaining)

# When has half of them gone?
whole <- medians(survfit(Surv(time, discharged) ~ 1, stays))
print(whole)

# How many does each part of the curve rest on?
curves(stays, "stay_counts.svg", remaining, events = TRUE)

# Do patients with surgery stay longer?
stays$group <- ifelse(stays$surgery == 1, "surgery", "no surgery")
curves(stays, "surgery.svg", remaining, events = TRUE)
surgery <- medians(survfit(Surv(time, discharged) ~ group, stays))
print(surgery)

# Do men and women differ?
by_sex <- transform(stays, group = ifelse(sex == 1, "men", "women"))
curves(by_sex, "sex.svg", remaining)
sexes <- medians(survfit(Surv(time, discharged) ~ group, by_sex))
print(sexes)

# What about both at once?
by_both <- transform(stays, group = paste0(ifelse(sex == 1, "men, ", "women, "), group))
curves(by_both, "both.svg", remaining)
both <- medians(survfit(Surv(time, discharged) ~ group, by_both))

# Which maker's parts last longer?
parts <- read.csv("data/parts.csv")
parts <- transform(parts, event = failed, group = manufacturer)
curves(parts, "parts.svg", "still working", "weeks")
made <- survfit(Surv(time, failed) ~ manufacturer, parts)
print(summary(made))
fails <- subset(steps_of(made), events > 0)
fails$step <- paste0(fails$group, ", week ", fails$time)
write.csv(rbind(whole, surgery, sexes, both, medians(made)), "medians.csv", row.names = FALSE, na = "")
write.csv(fails[, c("step", "at_risk", "events", "survival", "std_error", "lower", "upper")], "parts.csv", row.names = FALSE)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
