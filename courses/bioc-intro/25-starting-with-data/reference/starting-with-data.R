# The course's own code, episode "Starting with data" (25-starting-with-data.Rmd), chunk by
# chunk. Changes: the data is read from data/; print() shows what the course's console shows;
# plots go to SVG files; the tables are written with the columns the other programs write.
# Chunks that list installed packages or show an error on purpose are left out.
suppressPackageStartupMessages(library("lubridate"))
# Read the table.
rna <- read.csv("data/rnaseq.csv")
print(head(rna))
rna <- read.table(file = "data/rnaseq.csv", sep = ",", header = TRUE)
# Look at its columns.
str(rna)
# Pick rows and columns.
print(rna[1, 1]); print(rna[1, 6]); print(head(rna[, 1])); print(head(rna[1]))
print(rna[1:3, 7]); print(rna[3, ])
head_rna <- rna[1:6, ]
print(head_rna)
print(ncol(rna[, -1])); print(nrow(rna[-c(7:32428), ]))
print(head(rna["gene"])); print(head(rna[, "gene"])); print(head(rna[["gene"]])); print(head(rna$gene))
rna_200 <- rna[200, ]
n_rows <- nrow(rna)
rna_last <- rna[n_rows, ]
rna_middle <- rna[n_rows / 2, ]
rna_head <- rna[-(7:n_rows), ]
print(rna_200[, 1:3]); print(rna_last[, 1:3]); print(rna_middle[, 1:3])
write.csv(rna_head[, c("gene", "sample", "expression", "sex", "infection", "time")], "rna_head.csv", row.names = FALSE)
# Make factors.
sex <- factor(c("male", "female", "female", "male", "female"))
print(levels(sex)); print(nlevels(sex))
print(sex)
sex <- factor(sex, levels = c("male", "female"))
print(sex)
svg("sex.svg", 7, 7)
plot(sex)
invisible(dev.off())
print(as.character(sex))
print(levels(sex))
levels(sex) <- c("M", "F")
print(sex)
svg("sex_mf.svg", 7, 7)
plot(sex)
invisible(dev.off())
levels(sex) <- c("Male", "Female")
# Mix types in a table.
country_climate <- data.frame(
       country = c("Canada", "Panama", "South Africa", "Australia"),
       climate = c("cold", "hot", "temperate", "hot/temperate"),
       temperature = c(10, 30, 18, "15"),
       northern_hemisphere = c(TRUE, TRUE, FALSE, "FALSE"),
       has_kangaroo = c(FALSE, FALSE, FALSE, 1)
       )
str(country_climate)
# Make a matrix.
m <- matrix(1:9, ncol = 3, nrow = 3)
print(m)
set.seed(123)
m <- matrix(rnorm(3000), ncol = 3)
print(dim(m)); print(head(m))
# Work with dates.
my_date <- ymd("2015-01-01")
str(my_date)
my_date <- ymd(paste("2015", "1", "1", sep = "-"))
str(my_date)
x <- data.frame(year = c(1996, 1992, 1987, 1986, 2000, 1990, 2002, 1994, 1997, 1985),
                month = c(2,  3,  3, 10,  1,  8,  3,  4,  5,  5),
                day = c(24,  8,  1,  5,  8, 17, 13, 10, 11, 24),
                value = c(4,  5,  1,  9,  3,  8, 10,  2,  6,  7))
print(x)
print(paste(x$year, x$month, x$day, sep = "-"))
print(ymd(paste(x$year, x$month, x$day, sep = "-")))
x$date <- ymd(paste(x$year, x$month, x$day, sep = "-"))
str(x)
print(summary(x$date))
print(dmy(paste(x$day, x$month, x$year, sep = "-")))
write.csv(x, "dates.csv", row.names = FALSE)
# Keep different things in a list.
l <- list(1:10, letters, cars, list(1, 2, 3))
print(length(l))
str(l)
print(l[[1]]); print(l[1:2]); print(l[1])
# Save the table.
write.csv(rna[1:6, c("gene", "sample", "expression")], file = "my_rna.csv", row.names = FALSE)
