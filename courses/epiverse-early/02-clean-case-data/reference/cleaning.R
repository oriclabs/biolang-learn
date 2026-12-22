# The lesson in R with cleanepi, the course's own tool, and base R for what cleanepi doesn't count.
# The code is ours. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(cleanepi); library(dplyr); library(ggplot2)})
quiet <- function(x) suppressWarnings(suppressMessages(x))
line <- function(...) cat(..., "\n", sep = "")
bars <- function(data, column, file) {
  svg(file, width = 5.6, height = 3.2)
  print(ggplot(data, aes(.data[[column]])) + geom_histogram(binwidth = 1))
  invisible(dev.off())
}

# Look before you clean.
raw <- as_tibble(rio::import("data/simulated_ebola_2.csv", colClasses = c(age = "character", gender = "character"))) |>
  mutate(across(where(is.character), \(v) na_if(v, "")))
line(nrow(raw), " rows, ", ncol(raw), " columns: ", toString(names(raw)))
# cleanepi's scan_data() gives missing values as a share of the known ones. This is the share of all rows.
is_number <- function(v) grepl("^-?[0-9]+([.][0-9]+)?$", v)
looks_dated <- function(v) grepl("[0-9] ?/|^[0-9]{4}-", v)
scan_column <- function(name) {
  known <- na.omit(raw[[name]])
  number <- is_number(known); date <- looks_dated(known)
  data.frame(column = name, missing = 100 * mean(is.na(raw[[name]])), number = 100 * mean(number), date = 100 * mean(date), text = 100 * mean(!number & !date))
}
scanned <- bind_rows(lapply(c("age", "gender", "status", "date onset", "date sample", "region"), scan_column))
cat(with(scanned, sprintf("%s: missing %.1f%%, numbers %.1f%%, dates %.1f%%, text %.1f%%\n", column, missing, number, date, text)), sep = "")

# Standardize the column names.
# The first column has no name in the file.
named <- standardize_column_names(raw) |> rename(row = v1)
line("names: ", toString(names(named)))

# Remove what says nothing.
varied <- quiet(remove_constants(named))
line("columns left: ", toString(names(varied)))
small <- quiet(remove_constants(data.frame(a = c(1, 2, NA, NA), b = c(1, 3, NA, NA), c = c("x", "x", "x", NA), d = c("y", "y", NA, NA), e = NA_character_)))
line("small example: columns ", toString(names(small)), ", ", nrow(small), " rows")

# A repeated row counts one person twice.
cases <- quiet(remove_duplicates(varied))
line(nrow(varied) - nrow(cases), " repeated rows removed, ", nrow(cases), " left")

# Write every missing value one way.
messy <- data.frame(case_id = c("d1fafd", "53371b", "missing", "NAN"), outcome = c("NA", "nan", "Recover", "null"), hospital = c("Military Hospital", "Connaught Hospital", "other", "N/A"))
answered <- replace_missing_values(messy)
line("small example: ", sum(is.na(answered)), " of 12 values are missing")
cases <- replace_missing_values(cases, na_strings = common_na_strings)
holes <- data.frame(column = c("age", "gender", "status", "date_onset", "date_sample")) |> mutate(missing = sapply(column, \(k) sum(is.na(cases[[k]]))))
line("missing: ", paste(holes$column, holes$missing, collapse = ", "))

# Write every date one way.
# cleanepi tries several orders and takes the first that works, the day before the month.
dated <- function(data) quiet(standardize_dates(data, target_columns = c("date_onset", "date_sample")))
with_dates <- dated(cases)
cat(with(head(with_dates, 4), paste0("case ", case_id, ": onset ", date_onset, ", sample ", date_sample, "\n")), sep = "")
lost <- which(!is.na(cases$date_onset) & is.na(with_dates$date_onset))
line("no date can be read from ", length(lost), " onsets, such as ", paste(cases$date_onset[lost[1:2]], collapse = " and "))

# Check the order of events.
both_dates <- function(data) filter(data, !is.na(date_onset), !is.na(date_sample))
backwards <- function(data) nrow(attr(quiet(check_date_sequence(data, target_columns = c("date_onset", "date_sample"))), "report")$incorrect_date_sequence)
hundred <- both_dates(head(with_dates, 100))
line("first 100 cases: ", nrow(hundred), " with both dates, ", backwards(hundred), " sampled before they fell ill, ", nrow(hundred) - backwards(hundred), " in order")
line("all cases: ", nrow(both_dates(with_dates)), " with both dates, ", backwards(with_dates), " in the wrong order")

# Measure the time between two dates.
with_delays <- function(data) timespan(data, target_column = "date_onset", end_date = "date_sample", span_unit = "days", span_column_name = "reporting_delay")
delayed <- with_delays(with_dates)
plausible <- delayed |> distinct(case_id, .keep_all = TRUE) |> filter(reporting_delay >= 0, reporting_delay < 50)
line(sprintf("%d people with a delay from 0 to 49 days: median %.0f, mean %.2f", nrow(plausible), median(plausible$reporting_delay), mean(plausible$reporting_delay)))
bars(plausible, "reporting_delay", "delays.svg")

# Translate codes with a dictionary.
genders <- data.frame(options = c("1", "2", "M", "F", "m", "f"), values = c("male", "female"), grp = "gender", orders = 1:6)
decoded <- function(data) quiet(clean_using_dictionary(data, genders))
coded <- decoded(delayed)
line("written ", length(unique(delayed$gender)), " ways before: female ", sum(coded$gender == "female", na.rm = TRUE), ", male ", sum(coded$gender == "male", na.rm = TRUE), ", not known ", sum(is.na(coded$gender)))

# Turn words into numbers.
aged <- function(data) convert_to_numeric(data, target_columns = "age")
ages <- na.omit(aged(coded)$age)
line(sprintf("twenty-five is %.1f; ages known %d, mean %.2f, highest %.1f", numberize::numberize("twenty-five"), length(ages), mean(ages), max(ages)))

# Clean in one go.
cleaned <- raw |> standardize_column_names() |> rename(row = v1) |> remove_constants() |> remove_duplicates() |>
  replace_missing_values(na_strings = common_na_strings) |> dated() |> with_delays() |> decoded() |> aged() |> quiet()
line(nrow(cleaned), " rows, ", ncol(cleaned), " columns")
ids <- as.integer(cleaned$case_id)
line("case numbers from ", min(ids), " to ", max(ids), ", ", sum(duplicated(ids)), " used again")

# Question the guess.
# Dates such as 03/15/2015 must have the month first. Is there any that must have the day first?
slashed <- function(v) grepl("^[0-9]{2}/[0-9]{2}/[0-9]{4}$", v)
evidence <- function(name) {
  v <- cases[[name]][slashed(cases[[name]])]
  first <- as.integer(substr(v, 1, 2)); second <- as.integer(substr(v, 4, 5))
  data.frame(column = name, slashes = length(v), month_first = sum(second > 12), day_first = sum(first > 12), either = sum(first <= 12 & second <= 12 & first != second))
}
proof <- bind_rows(evidence("date_onset"), evidence("date_sample"))
cat(with(proof, sprintf("%s: %d with slashes, %d surely month first, %d surely day first, %d could be either\n", column, slashes, month_first, day_first, either)), sep = "")
american <- function(v, date) if_else(slashed(v), as.Date(v, "%m/%d/%Y"), date)
again <- data.frame(date_onset = american(cases$date_onset, with_dates$date_onset), date_sample = american(cases$date_sample, with_dates$date_sample))
differs <- function(k) sum(again[[k]] != with_dates[[k]], na.rm = TRUE)
line("read with the month first, ", differs("date_onset"), " onsets and ", differs("date_sample"), " samples change; ", backwards(again), " are in the wrong order")

# Practise on ten patients.
# cleanepi's own example table, with the births read month first.
patients <- readRDS(system.file("extdata", "test_df.RDS", package = "cleanepi")) |> standardize_column_names() |>
  mutate(date_of_birth = as.Date(date_of_birth, "%m/%d/%Y"))
admitted <- patients |>
  standardize_dates(target_columns = c("date_first_pcr_positive_test", "date_of_admission")) |>
  timespan(target_column = "date_first_pcr_positive_test", end_date = "date_of_admission", span_unit = "days", span_column_name = "days_to_admission") |>
  timespan(target_column = "date_of_birth", end_date = as.Date("2025-01-03"), span_unit = "years", span_column_name = "age_in_years", span_remainder_unit = "months") |> quiet() |>
  select(study_id, positive_test = date_first_pcr_positive_test, admission = date_of_admission, days_to_admission, date_of_birth, age_in_years, remainder_months)
cat(with(admitted, sprintf("%s: admitted %.0f days after the test, born %s, %s years and %s months\n", study_id, days_to_admission, date_of_birth, age_in_years, remainder_months)), sep = "")
bars(filter(admitted, days_to_admission >= 0), "days_to_admission", "admissions.svg")

save_table <- function(t, file) write.csv(t, file, row.names = FALSE, na = "")
save_table(scanned, "scan.csv")
save_table(holes, "missing.csv")
save_table(cleaned, "cleaned.csv")
save_table(proof, "formats.csv")
save_table(admitted, "patients.csv")
