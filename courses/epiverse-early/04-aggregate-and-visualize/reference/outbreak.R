# The lesson in R with incidence2, the course's own tool, and ggplot2. The code is ours. Run from
# the lesson's folder.
suppressPackageStartupMessages({library(incidence2); library(dplyr); library(tidyr); library(ggplot2)})
line <- function(...) cat(..., "\n", sep = "")

# Simulate an outbreak.
# The course simulates with simulist. Its random numbers are R's own, so this is a simulation of ours.
modulus <- 2147483647
first_day <- as.Date("2023-01-01")
day <- function(t) first_day + floor(t)
log_normal <- function(u, middle, spread) exp(middle + spread * qnorm(u))
contacts <- function(u) qpois(u, 2)
# Each case meets 2 people on average while infectious, and infects each with a chance of a half.
simulate <- function(seed, male_share, most = 1500) {
  state <- seed; infected <- 0; people <- list(); i <- 1
  while (i <= length(infected)) {
    u <- numeric(40)
    for (k in 1:40) { state <- (state * 48271) %% modulus; u[k] <- state / modulus }
    start <- infected[i]
    admitted <- u[4] < 0.2
    died <- u[5] < if (admitted) 0.5 else 0.05
    people[[i]] <- data.frame(id = i, sex = if (u[1] < male_share) "m" else "f", age = 1 + floor(90 * u[2]),
      case_type = if (u[3] < 0.5) "confirmed" else if (u[3] < 0.8) "probable" else "suspected", date_onset = day(start),
      date_admission = if (admitted) day(start + log_normal(u[6], 1.5, 0.5)) else as.Date(NA), outcome = if (died) "died" else "recovered", date_outcome = if (died) day(start + log_normal(u[7], 2.5, 0.5)) else as.Date(NA))
    infectious <- log_normal(u[8], 2, 0.5)
    if (length(infected) < most) {
      met <- seq_len(contacts(u[9]))
      infected <- c(infected, start + infectious * u[9 + 2 * met][u[8 + 2 * met] < 0.5])
    }
    i <- i + 1
  }
  bind_rows(people)
}
cases <- simulate(49, 0.5)
line(nrow(cases), " cases from ", format(min(cases$date_onset)), " to ", format(max(cases$date_onset)), ", ", sum(cases$outcome == "died"), " deaths")
cat(with(head(cases, 3), paste0("case ", id, ": ", sex, ", ", age, ", ", case_type, ", ill on ", date_onset, ", ", outcome, "\n")), sep = "")

# Count the cases of each day.
daily <- incidence(cases, date_index = "date_onset", interval = "daily", complete_dates = TRUE)
top <- keep_peaks(daily, first_only = TRUE)
line(nrow(daily), " days, ", sum(daily$count == 0), " without a case; most on ", format(top$date_index), ": ", top$count)

# Count by week.
weekly <- incidence(cases, date_index = "date_onset", interval = "isoweek", complete_dates = TRUE)
top <- keep_peaks(weekly, first_only = TRUE)
line(nrow(weekly), " weeks, ", sum(weekly$count == 0), " without a case; most in ", format(top$date_index), ": ", top$count)

# Count groups apart.
# A row for every week and group, zeros included: each group then has the same dates.
grouped <- incidence(cases, date_index = "date_onset", groups = c("sex", "case_type"), interval = "isoweek", complete_dates = TRUE)
line(nrow(grouped), " rows for ", nrow(distinct(as.data.frame(grouped), sex, case_type)), " groups, ", sum(grouped$count > 0), " of them with cases")
total <- function(by) tapply(grouped$count, grouped[[by]], sum)
line("women ", total("sex")["f"], ", men ", total("sex")["m"], "; ", paste(names(total("case_type")), total("case_type"), collapse = ", "))

# Count two dates every two weeks.
# Periods of 14 days, counted from 1970-01-01.
biweekly <- incidence(cases, date_index = c("date_onset", "date_outcome"), groups = c("sex", "case_type"), interval = 14) |> filter(!is.na(date_index))
biweekly_table <- as.data.frame(biweekly) |> transmute(what = as.character(count_variable), start = as.Date(date_index), sex, case_type, count) |> arrange(what, start, sex, case_type)
line(nrow(biweekly_table), " rows with cases; outcomes from ", format(min(biweekly_table$start[biweekly_table$what == "date_outcome"])))

# Draw the epidemic curve.
draw <- function(p, file, width = 5.6, height = 3.2) { svg(file, width = width, height = height); suppressWarnings(print(p)); invisible(dev.off()) }
draw(plot(daily), "daily.svg")
draw(plot(weekly), "weekly.svg")
draw(plot(weekly) + labs(x = "Time (in weeks)", y = "Number of cases", title = "Epidemic curve, simulated outbreak"), "weekly_titled.svg")

# Draw the groups.
draw(plot(grouped) + labs(x = "Time (in weeks)", y = "weekly cases"), "weekly_groups.svg", 7.2, 4.2)
draw(plot(grouped, fill = "case_type"), "weekly_types.svg", 7.2)
draw(plot(grouped, fill = "sex", angle = 45), "weekly_sexes.svg", 7.2)
draw(plot(regroup(biweekly, "case_type"), fill = "case_type"), "biweekly.svg", 5.6, 4.2)

# Describe a curve.
# Another outbreak, in which one case in five is a man.
other <- simulate(19, 0.2)
by_sex <- incidence(other, date_index = "date_onset", groups = "sex", interval = "isoweek", complete_dates = TRUE)
early <- as.data.frame(by_sex) |> group_by(sex) |> mutate(week = row_number() - 1, start = as.Date(date_index)) |> slice_head(n = 15)
fits <- early |> nest() |> mutate(model = lapply(data, \(d) glm(count ~ week, data = d, family = poisson)))
summary <- as.data.frame(by_sex) |> group_by(sex) |> summarise(cases = sum(count), peak = max(count), peak_week = format(date_index[which.max(count)])) |>
  mutate(growth = sapply(fits$model[match(sex, fits$sex)], \(m) coef(m)[["week"]]), doubling_weeks = log(2) / growth)
cat(with(summary, sprintf("%s: %d cases, peak %d in %s, doubling every %.1f weeks at first\n", sex, cases, peak, peak_week, doubling_weeks)), sep = "")

# Fit the growth, with a band for its uncertainty.
growth <- fits |> arrange(sex) |> reframe({
  p <- predict(model[[1]], se.fit = TRUE)
  data.frame(start = data[[1]]$start, count = exp(p$fit), low = exp(p$fit - qnorm(0.975) * p$se.fit), high = exp(p$fit + qnorm(0.975) * p$se.fit))
}) |> as.data.frame()
last <- growth |> filter(start == max(start))
cat(with(last, sprintf("%s: %.1f cases expected in week 15, between %.1f and %.1f\n", sex, count, low, high)), sep = "")
# incidence2 puts an ISO week on the axis as whole weeks since 1970.
fitted <- growth |> mutate(date_index = grates::as_isoweek(start))
draw(plot(by_sex, angle = 45, alpha = 0.3) + geom_ribbon(aes(date_index, ymin = low, ymax = high), data = fitted, inherit.aes = FALSE, fill = "#f1de07", alpha = 0.5) + geom_line(aes(date_index, count), data = fitted, inherit.aes = FALSE) +
  labs(x = "Time (in weeks)", y = "Number of new cases"), "growth.svg", 7.2)

# Add up the cases.
cumulative <- cumulate(weekly)
line("half of all cases by the week of ", format(as.Date(cumulative$date_index[which(cumulative$cumulative_count >= nrow(cases) / 2)[1]])))
draw(plot(cumulative) + labs(y = "cumulative count"), "cumulative.svg")

# Work back to the exposure.
# Measles: days from infection to illness, log-normal (Lessler and others, 2009).
incubation <- data.frame(days = seq(0, 25, 0.1)) |> mutate(density = dlnorm(days, 2.526, 0.207))
line(sprintf("measles: half fall ill within %.1f days, 95 of 100 between %.1f and %.1f", exp(2.526), exp(2.526 - 1.96 * 0.207), exp(2.526 + 1.96 * 0.207)))
draw(ggplot(incubation, aes(days, density)) + geom_area(fill = "#0077BB", alpha = 0.3, colour = "black") + theme_bw() + labs(x = "Days since infection", y = "Density"), "incubation.svg")

# A meal shared on day 0 to 2, and an incubation period of 3 to 7 days.
meal <- data.frame(day = 3:9, cases = c(1, 3, 6, 5, 3, 2, 1))
line("first case on day ", min(meal$day), ", last on day ", max(meal$day), ": exposed between day ", min(meal$day) - 3, " and day ", max(meal$day) - 7)
draw(ggplot(meal, aes(day, cases)) + annotate("rect", xmin = 0, xmax = 2, ymin = 0, ymax = 8.2, fill = "red", alpha = 0.15) + geom_col(width = 0.8, fill = "steelblue", colour = "white") +
  geom_vline(xintercept = c(3, 9), linetype = "dashed", colour = c("darkgreen", "purple")) +
  annotate("segment", x = c(0, 2), xend = c(3, 9), y = c(6.8, 7.5), colour = c("darkgreen", "purple")) +
  annotate("text", x = c(1.5, 5.5, 1, 3.15, 8.85), y = c(7.15, 7.85, 4.8, 6.3, 6.3), hjust = c(0.5, 0.5, 0.5, 0, 1), size = 3.2, colour = c("darkgreen", "purple", "red", "darkgreen", "purple"),
    label = c("Shortest incubation", "Longest incubation", "Exposed here", "First case", "Last case")) +
  scale_x_continuous(breaks = 0:10) + coord_cartesian(ylim = c(0, 8.2)) + theme_classic() + labs(title = "Work back from the first and the last case", x = "Day", y = "Number of cases"), "exposure.svg", 6.4, 3.8)

# Make the plot your own.
styled <- function(p) p + theme_minimal() + scale_x_date(date_labels = "%d %b") + theme(plot.title = element_text(hjust = 0.5), axis.text.x = element_text(angle = 45, hjust = 1))
draw(styled(ggplot(as.data.frame(daily), aes(date_index, count)) + geom_col(width = 1, fill = "lightblue", colour = "blue") + labs(title = "Daily outbreak cases", x = "Date", y = "Number of new cases")), "daily_styled.svg")
daily_sexes <- incidence(cases, date_index = "date_onset", groups = "sex", interval = "daily", complete_dates = TRUE) |> as.data.frame()
draw(styled(ggplot(daily_sexes, aes(date_index, count, fill = sex)) + geom_col(width = 1) + scale_fill_manual(values = c("lightblue", "lightpink")) + facet_wrap(~sex) + labs(title = "Daily outbreak cases by sex", x = "Date", y = "Number of cases")), "daily_sexes.svg", 7.2)

save_table <- function(t, file) write.csv(t, file, row.names = FALSE, na = "")
weeks_table <- function(t) as.data.frame(t) |> mutate(start = as.Date(date_index), label = format(date_index))
save_table(cases, "linelist.csv")
save_table(as.data.frame(daily) |> select(start = date_index, count), "daily.csv")
save_table(weeks_table(weekly) |> select(start, label, count), "weekly.csv")
save_table(weeks_table(grouped) |> arrange(sex, case_type, start) |> mutate(row = paste(sex, case_type, label)) |> select(row, start, label, sex, case_type, count), "groups.csv")
save_table(biweekly_table |> mutate(row = paste(what, start, sex, case_type), .before = 1), "biweekly.csv")
save_table(summary, "summary.csv")
save_table(growth |> mutate(row = paste(sex, format(grates::as_isoweek(start))), .before = 1), "growth.csv")
