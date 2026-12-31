# The lesson in R, written by us: maftools, and plots of ggplot2.
# Run from the lesson's folder, with data/ beside it.
suppressMessages({
  library(maftools)
  library(ggplot2)
  library(survival)
  library(patchwork)
})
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

# Who was followed, and for how long?
laml <- read.maf("data/tcga_laml.maf.gz", clinicalData = "data/tcga_laml_annot.tsv", verbose = FALSE)
# The days of follow-up, and 1 for patients who died. A few have no time and are left out.
clinical <- read.delim("data/tcga_laml_annot.tsv")
followed <- with(clinical, data.frame(patient = Tumor_Sample_Barcode, time = days_to_last_followup, event = Overall_Survival_Status))
followed <- followed[followed$patient %in% levels(laml@data$Tumor_Sample_Barcode) & is.finite(followed$time), ]
cat(nrow(followed), "patients have a time;", sum(followed$event), "died\n")

# Do patients with a changed DNMT3A live as long?
who <- lapply(split(as.character(laml@data$Tumor_Sample_Barcode), laml@data$Hugo_Symbol), unique)
split_by <- function(group) transform(followed, group = ifelse(patient %in% group, "changed", "unchanged"))
medians_of <- function(what, group) {
  m <- medians(survfit(Surv(time, event) ~ group, split_by(group)))
  transform(m, group = paste0(what, ": ", group))
}
one <- medians_of("DNMT3A", who$DNMT3A)
print(one)
print(survdiff(Surv(time, event) ~ group, split_by(who$DNMT3A)))
curves(split_by(who$DNMT3A), "dnmt3a.svg")

# What about two changes in the same patient?
print(survGroup(laml, top = 20, geneSetSize = 2, time = "days_to_last_followup", Status = "Overall_Survival_Status", verbose = FALSE))
top <- head(as.character(getGeneSummary(laml)$Hugo_Symbol), 20)
pair_row <- function(p) {
  both <- intersect(who[[p[1]]], who[[p[2]]])
  if (length(both) < 5) return(NULL)
  rows <- split_by(both)
  cox <- summary(coxph(Surv(time, event) ~ I(group == "changed"), rows))$conf.int
  data.frame(pair = paste(sort(p, method = "radix"), collapse = " + "), changed = sum(rows$group == "changed"), unchanged = sum(rows$group != "changed"), hazard_ratio = cox[1], lower = cox[3], upper = cox[4], p = survdiff(Surv(time, event) ~ group, rows)$pvalue)
}
pairs <- do.call(rbind, apply(combn(top, 2), 2, pair_row, simplify = FALSE))
pairs <- pairs[order(pairs$p), ]
pairs$p_adjusted <- p.adjust(pairs$p, "BH")
print(pairs)
write.csv(pairs, "pairs.csv", row.names = FALSE)
draw(ggplot(pairs, aes(hazard_ratio, factor(pair, rev(pair)))) + geom_vline(xintercept = 1, linetype = "dashed") + geom_pointrange(aes(xmin = lower, xmax = upper)) + scale_x_log10() + labs(x = "hazard ratio", y = NULL), "pairs.svg", 6, 3.8)

# How do patients with both FLT3 and DNMT3A fare?
both <- intersect(who$FLT3, who$DNMT3A)
two <- medians_of("both", both)
print(two)
curves(split_by(both), "both.svg")
write.csv(rbind(one, two), "medians.csv", row.names = FALSE)

# Is the median time of the guide the same?
print(tapply(followed$time, split_by(who$DNMT3A)$group, median))

# Are these the numbers of the maftools guide?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
