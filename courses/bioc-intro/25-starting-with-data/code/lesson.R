# Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
# tables of mixed types, matrices, dates and lists, as the course's episode works through them.
# Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
# influenza infection (Blackmore and others, 2017). One row per gene and sample.
library(biolang)
words <- function(x) paste(x, collapse = " ")

# Read the table.
rna <- read.csv("data/rnaseq.csv")
cat(sprintf("dim %d %d\n", nrow(rna), ncol(rna)))
cat(sprintf("first genes %s\n", words(head(rna$gene))))

# Look at its columns.
cat(sprintf("columns %s\n", words(colnames(rna))))
cat(sprintf("%d genes, %d samples\n", length(unique(rna$gene)), length(unique(rna$sample))))

# Pick rows and columns.
# R counts rows and columns from 1.
cat(sprintf("[1, 1] %s; [1, 6] %s\n", rna[1, 1], rna[1, 6]))
cat(sprintf("first three of column 7 %s\n", words(rna[1:3, 7])))
n_rows <- nrow(rna)
row_text <- function(r) sprintf("%s %s %s", rna[r, 1], rna[r, 2], rna[r, 3])
cat(sprintf("row 200 %s\n", row_text(200)))
cat(sprintf("last row %s\n", row_text(n_rows)))
# R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5.
cat(sprintf("middle row %s\n", row_text(n_rows / 2)))
rna_head <- rna[-(7:n_rows), ]
cat(sprintf("without the first column %d columns; head %d rows\n", ncol(rna[, -1]), nrow(rna_head)))
write.csv(rna_head[, c("gene", "sample", "expression", "sex", "infection", "time")], "rna_head.csv", row.names = FALSE)

# Make factors.
sex <- factor(c("male", "female", "female", "male", "female"))
cat(sprintf("levels %s (%d)\n", words(levels(sex)), nlevels(sex)))
sex <- factor(sex, levels = c("male", "female"))
counts <- table(sex)
cat(sprintf("counts %s\n", paste(names(counts), as.integer(counts), collapse = ", ")))
bars <- function(values, order) bl$layered_plot(data.frame(sex = values), list(
  x = "sex", x_levels = order, theme = "base", width = 504L, height = 504L,
  xlabel = "", ylabel = "", legend = FALSE, layers = list(list(geom = "bar"))))
invisible(bl$save_svg(bars(as.character(sex), levels(sex)), "sex.svg"))
# New names for the levels: male becomes M, female F.
levels(sex) <- c("M", "F")
cat(sprintf("renamed %s\n", words(as.character(sex))))
invisible(bl$save_svg(bars(as.character(sex), levels(sex)), "sex_mf.svg"))

# Mix types in a table.
# BioLang's typeof() names each value's type once it is in BioLang.
country_climate <- data.frame(
  country = c("Canada", "Panama", "South Africa", "Australia"),
  climate = c("cold", "hot", "temperate", "hot/temperate"),
  temperature = c("10", "30", "18", "15"),
  northern_hemisphere = c("TRUE", "TRUE", "FALSE", "FALSE"),
  has_kangaroo = c(0L, 0L, 0L, 1L))
cat(sprintf("country_climate %d rows; temperature is %s, has_kangaroo is %s\n", nrow(country_climate),
  bl$typeof(country_climate$temperature[1]), bl$typeof(country_climate$has_kangaroo[1])))

# Make a matrix.
# R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column.
m <- matrix(1:9, ncol = 3, nrow = 3)
cat(sprintf("matrix rows %s\n", paste(apply(m, 1, words), collapse = " / ")))
invisible(bl$set_seed(123L))
big <- matrix(unlist(bl$rnorm(3000L)), ncol = 3)
cat(sprintf("random matrix %d %d\n", nrow(big), ncol(big)))

# Work with dates.
# Base R's as.Date() reads year-month-day text, as lubridate's ymd() does.
cat(sprintf("my_date %s\n", as.Date("2015-01-01")))
x <- data.frame(year = c(1996, 1992, 1987, 1986, 2000, 1990, 2002, 1994, 1997, 1985),
  month = c(2, 3, 3, 10, 1, 8, 3, 4, 5, 5),
  day = c(24, 8, 1, 5, 8, 17, 13, 10, 11, 24),
  value = c(4, 5, 1, 9, 3, 8, 10, 2, 6, 7))
pasted <- paste(x$year, x$month, x$day, sep = "-")
cat(sprintf("pasted %s\n", words(pasted)))
x$date <- as.Date(pasted)
cat(sprintf("dates %s\n", words(format(x$date))))
sorted_dates <- sort(x$date)
cat(sprintf("earliest %s median %s latest %s\n", sorted_dates[1], median(x$date), sorted_dates[10]))
from_dmy <- as.Date(paste(x$day, x$month, x$year, sep = "-"), format = "%d-%m-%Y")
cat(sprintf("day first gives the same %s\n", tolower(identical(from_dmy, x$date))))
x$date <- format(x$date)
write.csv(x, "dates.csv", row.names = FALSE)

# Keep different things in a list.
l <- list(1:10, letters, x, list(1, 2, 3))
cat(sprintf("list of %d; first %s; letters %d; table rows %d\n", length(l), words(l[[1]]), length(l[[2]]), nrow(l[[3]])))

# Save the table.
write.csv(rna[1:6, c("gene", "sample", "expression")], "my_rna.csv", row.names = FALSE)
cat("saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg\n")
