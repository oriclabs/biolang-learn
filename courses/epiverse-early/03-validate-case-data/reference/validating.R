# The lesson in R with linelist, the course's own tool. The code is ours. Run from the lesson's
# folder, with data/ beside it.
suppressPackageStartupMessages({library(linelist); library(dplyr)})

# Read the clean table.
cases <- as_tibble(rio::import("data/cleaned_data.csv"))
cat(nrow(cases), " cases, columns ", toString(names(cases)), "\n", sep = "")

# Say which column plays which part.
# linelist knows the parts, and the classes each may have: tags_types().
linelist <- make_linelist(cases, id = "case_id", date_onset = "date_onset", gender = "gender", age = "age", date_reporting = "date_sample")
asked <- c("age", "date_onset", "date_reporting", "gender", "id")
cat(paste0(asked, ": column ", unlist(tags(linelist)[asked]), "\n"), sep = "")

# Check that the parts are what they should be.
kind <- function(v) if (inherits(v, "Date")) "date" else if (is.numeric(v)) "number" else "text"
should <- c(age = "number", date_onset = "date or number", gender = "text")
check <- function(name, list, part = asked) {
  data.frame(check = paste0(name, ": ", part), when = name, part, column = unlist(tags(list)[part]), found = sapply(part, \(p) kind(tags_df(list)[[p]])),
             ok = sapply(part, \(p) if (any(class(tags_df(list)[[p]]) %in% tags_types()[[p]])) "yes" else "no"), row.names = NULL)
}
tell <- function(c) cat(with(c, paste0(when, ": ", part, ", ", found, ifelse(ok == "yes", "", paste(", should be", should[part])), "\n")), sep = "")
checks <- check("today", linelist)
tell(checks)

# See what a change of kind does.
age_words <- cases |> mutate(age = ifelse(is.na(age), NA, paste(age, "years"))) |> make_linelist(age = "age")
dates_dotted <- cases |> mutate(date_onset = format(date_onset, "%d.%m.%Y")) |> make_linelist(date_onset = "date_onset")
gender_codes <- cases |> mutate(gender = as.integer(as.factor(gender))) |> make_linelist(gender = "gender")
# make_linelist() refuses a column that isn't there.
renamed <- try(cases |> rename(years = age) |> make_linelist(age = "age"), silent = TRUE)
stopifnot(inherits(renamed, "try-error"))
changed <- bind_rows(check("age in words", age_words, "age"), check("dates with dots", dates_dotted, "date_onset"), check("gender in codes", gender_codes, "gender"),
                     data.frame(check = "column renamed: age", when = "column renamed", part = "age", column = "age", found = "missing", ok = "no"))
tell(changed)

# Stop the analysis when a check fails.
passes <- function(list) tolower(!inherits(try(suppressMessages(validate_linelist(list)), silent = TRUE), "try-error"))
cat("today's list passes: ", passes(linelist), "; with ages in words: ", passes(age_words), "\n", sep = "")

# Notice when a part gets lost.
genders <- withCallingHandlers(linelist |> select(case_id, gender), warning = function(w) {
  lost <- setdiff(asked, c("id", "gender"))
  stopifnot(all(sapply(lost, grepl, conditionMessage(w))))
  cat("Note: these parts lost their column: ", toString(lost), "\n", sep = "")
  invokeRestart("muffleWarning")
}) |> as_tibble() |> filter(!is.na(gender)) |> count(gender, name = "cases") |> arrange(desc(cases))
cat(paste0(genders$gender, ": ", genders$cases, "\n"), sep = "")
suppressMessages(lost_tags_action("error"))
strict <- try(linelist |> select(case_id, gender), silent = TRUE)
suppressMessages(lost_tags_action("warning"))
cat("with strict on, the analysis ", if (inherits(strict, "try-error")) "stops\n" else "goes on\n", sep = "")

# Keep the parts under their own names.
tagged <- linelist |> validate_linelist() |> tags_df() |> suppressMessages()
cat(nrow(tagged), " rows, ", ncol(tagged), " columns: ", toString(sort(names(tagged))), "\n", sep = "")

save_table <- function(t, file) write.csv(t, file, row.names = FALSE, na = "")
save_table(bind_rows(checks, changed), "checks.csv")
save_table(genders, "genders.csv")
save_table(tagged |> mutate(row = row_number()) |> select(row, id, date_onset, date_reporting, gender, age), "tagged.csv")
