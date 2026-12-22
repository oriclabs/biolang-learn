# The lesson in R: rio reads the files, as in the course, and DBI with RSQLite stands in for its
# public MySQL server. The code is ours. Run from the lesson's folder, with data/ beside it.
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(DBI)})

# Read a table from a file.
daily <- rio::import("data/ebola_cases_2.csv")
cat(nrow(daily), " days, columns ", toString(names(daily)), "\n", sep = "")
cat(sum(daily$confirm), "confirmed cases\n")

# The date is spread over three columns: one date is easier to use.
days <- daily |> transmute(date = as.Date(ISOdate(year, month, day)), confirm)
cat("from", format(min(days$date)), "to", format(max(days$date)), "\n", sep = " ")

# Plot the cases of each day.
svg("daily_cases.svg", width = 5.6, height = 3.2)
ggplot(days, aes(date, confirm)) + geom_col(width = 0.9, fill = "#595959") +
  labs(x = "Date", y = "Confirmed cases")
invisible(dev.off())

# Read a file inside an archive.
marburg <- rio::import("data/Marburg.zip")
cat(nrow(marburg), "people,", ncol(marburg), "columns\n")

# Two spellings of "not known" become missing values.
known <- function(v) ifelse(v %in% c("", "NK"), NA, v)
people <- marburg |> transmute(id = ID, gender = Gender, age = Age, district = known(Location_District))
reports <- marburg |> transmute(id = ID, status = Case_status, outcome = known(Outcome), died = known(as.character(Date_death)))
cat("district not known for ", sum(is.na(people$district)), ", outcome for ", sum(is.na(reports$outcome)), "\n", sep = "")

# Put the tables in a database.
db <- dbConnect(RSQLite::SQLite(), ":memory:")
dbWriteTable(db, "people", people)
dbWriteTable(db, "reports", reports)
cat(nrow(people), "people and", nrow(reports), "reports stored\n")
cat("tables:", toString(dbListTables(db)), "\n")

# Ask the database a question.
women <- dbGetQuery(db, "SELECT id, gender, age, district FROM people WHERE gender = 'female' AND district IS NOT NULL ORDER BY id DESC LIMIT 5")
cat(sprintf("%d: %s, %s, %s\n", women$id, women$gender, women$age, women$district), sep = "")

# Join two tables in the database.
bata <- dbGetQuery(db, "SELECT people.id, age, status, outcome, died FROM people LEFT JOIN reports ON people.id = reports.id WHERE district = ? AND outcome = 'death' ORDER BY died IS NULL, died, people.id", params = list("Bata"))
cat(nrow(bata), "deaths in Bata, the first on", bata$died[1], "\n")

# Take only the answer.
# Here dplyr writes the SQL, as in the course.
districts <- left_join(tbl(db, "people"), tbl(db, "reports"), by = "id") |>
  filter(status != "discarded") |> mutate(district = coalesce(district, "not known")) |> group_by(district) |>
  summarise(people = n(), confirmed = sum(as.integer(status == "confirmed"), na.rm = TRUE), probable = sum(as.integer(status == "probable"), na.rm = TRUE), deaths = sum(as.integer(outcome == "death"), na.rm = TRUE)) |>
  arrange(desc(people), district) |> collect()
cat(with(districts, sprintf("%s: %d people, %d confirmed, %d probable, %d deaths\n", district, people, confirmed, probable, deaths)), sep = "")
dbDisconnect(db)

write.csv(days, "daily.csv", row.names = FALSE, quote = FALSE)
write.csv(women, "women.csv", row.names = FALSE, quote = FALSE)
write.csv(bata, "bata.csv", row.names = FALSE, quote = FALSE, na = "")
write.csv(districts, "districts.csv", row.names = FALSE, quote = FALSE)
