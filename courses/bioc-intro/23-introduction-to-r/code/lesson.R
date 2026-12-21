# Introduction to R, in R with BioLang: values, names, functions, vectors, missing values,
# sequences and random numbers, as the course's episode works through them.
# No data file: every value is typed in or drawn at random, as the course does.
library(biolang)
words <- function(x) paste(tolower(as.character(x)), collapse = " ")

# Do arithmetic.
cat(sprintf("3 + 5 = %d\n", as.integer(3 + 5)))
cat(sprintf("12 / 7 = %.6f\n", 12 / 7))

# Create objects.
weight_kg <- 55
cat(sprintf("weight_kg %d, in pounds %.1f\n", as.integer(weight_kg), 2.2 * weight_kg))
weight_kg <- 57.5
weight_lb <- 2.2 * weight_kg
cat(sprintf("weight_kg %.1f, weight_lb %.1f\n", weight_kg, weight_lb))
# The course's quiz: which values do mass and age end with?
mass <- 47.5
age <- 122
mass <- mass * 2.0
age <- age - 20
mass_index <- mass / age
cat(sprintf("mass %.1f age %d mass_index %.6f\n", mass, as.integer(age), mass_index))

# Call functions.
cat(sprintf("round(3.14159) %s\n", round(3.14159)))
cat(sprintf("round(3.14159, 2) %s\n", round(3.14159, 2)))

# Make vectors.
weight_g <- c(50, 60, 65, 82)
molecules <- c("dna", "rna", "protein")
cat(sprintf("weight_g %s (%d values)\n", words(weight_g), length(weight_g)))
cat(sprintf("molecules %s (%d values)\n", words(molecules), length(molecules)))
weight_g <- c(30, weight_g, 90)
cat(sprintf("weight_g %s\n", words(weight_g)))

# See how types mix.
# An R vector turns mixed values into one type, so the course's mixes are made as lists here;
# BioLang's typeof() names each value's type once it is in BioLang.
num_char <- list(1L, 2L, 3L, "a")
num_logical <- list(1L, 2L, 3L, TRUE, FALSE)
char_logical <- list("a", "b", "c", TRUE)
tricky <- list(1L, 2L, 3L, "4")
mixes <- list(num_char = num_char, num_logical = num_logical, char_logical = char_logical, tricky = tricky)
for (name in names(mixes)) cat(sprintf("%s types %s\n", name, paste(sapply(mixes[[name]], bl$typeof), collapse = " ")))

# Pick values.
# R counts from 1.
molecules <- c("dna", "rna", "peptide", "protein")
cat(sprintf("second %s; third and second %s\n", molecules[2], words(molecules[c(3, 2)])))
cat(sprintf("more %s\n", words(molecules[c(1, 2, 3, 2, 1, 4)])))
cat(sprintf("all but the first %s; all but the 1st and 3rd %s\n", words(molecules[-1]), words(molecules[-c(1, 3)])))
weight_g <- c(21, 34, 39, 54, 55)
cat(sprintf("by a mask %s\n", words(weight_g[c(TRUE, FALSE, TRUE, TRUE, FALSE)])))
cat(sprintf("tests %s\n", words(weight_g > 50)))
cat(sprintf("above 50 %s\n", words(weight_g[weight_g > 50])))
cat(sprintf("below 30 or above 50 %s\n", words(weight_g[weight_g < 30 | weight_g > 50])))
cat(sprintf("at least 30 and 21 %d values\n", length(weight_g[weight_g >= 30 & weight_g == 21])))
molecules <- c("dna", "rna", "protein", "peptide")
wanted <- c("rna", "dna", "metabolite", "peptide", "glycerol")
cat(sprintf("rna or dna %s\n", words(molecules[molecules == "rna" | molecules == "dna"])))
cat(sprintf("in the list %s\n", words(molecules %in% wanted)))
cat(sprintf("those %s\n", words(molecules[molecules %in% wanted])))

# Compare text.
# Text is compared letter by letter: "four" comes after "five" as "o" comes after "i".
cat(sprintf("\"four\" > \"five\" %s\n", tolower("four" > "five")))

# Name the values.
x <- c(1, 5, 3, 5, 10)
names(x) <- c("A", "B", "C", "D", "E")
cat(sprintf("names %s\n", paste(names(x), collapse = " ")))
cat(sprintf("A and C %s\n", words(x[c("A", "C")])))

# Handle missing values.
heights <- c(2, 4, 4, NA, 6)
cat(sprintf("mean %.1f max %s without the missing value\n", mean(heights, na.rm = TRUE), max(heights, na.rm = TRUE)))
heights <- c(63, 69, 60, 65, NA, 68, 61, 70, 61, 59, 64, 69, 63, 63, NA, 72, 65, 64, 70, 63, 65)
heights_no_na <- heights[!is.na(heights)]
cat(sprintf("%d heights, median %.1f, above 67: %d\n", length(heights_no_na), median(heights_no_na),
  length(heights_no_na[heights_no_na > 67])))

# Make sequences.
cat(sprintf("three zeros %s; two false %s\n", words(numeric(3)), words(logical(2))))
cat(sprintf("rep(-1, 5) %s\n", words(rep(-1, 5))))
cat(sprintf("rep(c(1, 2, 3), 5) %s\n", words(rep(c(1, 2, 3), 5))))
cat(sprintf("each 5 times %s\n", words(rep(c(1, 2, 3), each = 5))))
cat(sprintf("seq(1, 20, by = 2) %s\n", words(seq(from = 1, to = 20, by = 2))))
cat(sprintf("1:5 %s\n", words(1:5)))
cat(sprintf("three from 1 to 20 %s\n", paste(sprintf("%.1f", seq(from = 1, to = 20, length.out = 3)), collapse = " ")))

# Draw random numbers.
# A seed makes the draws the same every run. BioLang's generator is not R's: the numbers
# differ from the course's, but every language here gets BioLang's.
invisible(bl$set_seed(123L))
first <- unlist(bl$sample(as.list(1:10), 10L))
invisible(bl$set_seed(123L))
again <- unlist(bl$sample(as.list(1:10), 10L))
cat(sprintf("the same seed, the same order: %s; all of 1 to 10: %s\n", tolower(identical(first, again)),
  tolower(identical(as.integer(sort(first)), 1:10))))
invisible(bl$set_seed(1L))
with_replacement <- sapply(1:10, function(i) bl$random_int(1L, 5L))
cat(sprintf("ten draws from 1 to 5, all in range: %s\n", tolower(all(with_replacement >= 1 & with_replacement <= 5))))
invisible(bl$set_seed(1L))
n01 <- unlist(bl$rnorm(1000L))
n100 <- unlist(bl$rnorm(1000L, 100, 5))
cat(sprintf("N(0, 1) mean %.2f sd %.2f; N(100, 5) mean %.1f sd %.1f\n", mean(n01), sd(n01), mean(n100), sd(n100)))
invisible(bl$save_svg(bl$density(n01, list(title = "", xlab = "N(0, 1)", theme = "base")), "normal_0_1.svg"))
invisible(bl$save_svg(bl$density(n100, list(title = "", xlab = "N(100, 5)", theme = "base")), "normal_100_5.svg"))
cat("saved normal_0_1.svg normal_100_5.svg\n")
