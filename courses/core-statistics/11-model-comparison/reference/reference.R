# The lesson in R, written by us: the tests of base R and the plots of ggplot2, as in the course.
# Run from the lesson's folder, with data/ beside it.
library(ggplot2)

draw <- function(plot, file, width = 4.8, height = 3.4) {
  svg(file, width = width, height = height)
  print(plot)
  invisible(dev.off())
}
dark <- c("#1B9E77", "#D95F02", "#7570B3")
# The dots of each group, with the fitted values of a model as lines.
lines_of <- function(rows, x, y, by, model, file) {
  rows$fitted <- fitted(model)
  draw(ggplot(rows, aes(.data[[x]], .data[[y]], colour = .data[[by]])) + geom_point() + geom_line(aes(y = fitted)) + scale_colour_manual(values = dark) + labs(x = x, y = y, colour = by), file)
}
judge <- function(what, model) {
  one <- data.frame(model = paste0(what, ": ", gsub(" ", "", deparse1(formula(model)))), parameters = length(coef(model)), aic = AIC(model), step_aic = extractAIC(model)[2])
  print(one)
  one
}

# What decides how many eggs a ladybird lays?
ladybirds <- read.csv("data/CS5-Ladybird.csv")
draw(ggplot(ladybirds, aes(x = male, y = eggs)) + geom_boxplot() + geom_jitter(width = 0.05), "eggs_box.svg")
lines_of(ladybirds, "weight", "eggs", "male", lm(eggs ~ weight * male, data = ladybirds), "eggs_lines.svg")

# May the interaction go?
of <- function(f) judge("ladybirds", lm(f, data = ladybirds))
crossed <- of(eggs ~ weight * male)
added <- of(eggs ~ weight + male)

# May one of the two go?
male <- of(eggs ~ male)
weight <- of(eggs ~ weight)

# May the last one go?
none <- of(eggs ~ 1)
print(coef(lm(eggs ~ weight, data = ladybirds)))

# Can the program do it alone?
# step() does all of it. For the table the same models are judged one by one, in the order in which it tries them.
trees <- read.csv("data/CS5-Trees.csv")
step(lm(volume ~ girth * height, data = trees))
air <- read.csv("data/CS5-pm2_5.csv")
step(lm(pm2_5 ~ avg_temp + rain_mm + wind_m_s * location, data = air))
wood <- list(volume ~ girth + height + girth:height, volume ~ girth + height)
dust <- list(pm2_5 ~ avg_temp + rain_mm + wind_m_s + location + wind_m_s:location, pm2_5 ~ rain_mm + wind_m_s + location + wind_m_s:location, pm2_5 ~ avg_temp + wind_m_s + location + wind_m_s:location,
  pm2_5 ~ avg_temp + rain_mm + wind_m_s + location, pm2_5 ~ wind_m_s + location + wind_m_s:location, pm2_5 ~ avg_temp + wind_m_s + location, pm2_5 ~ wind_m_s + location)
models <- rbind(crossed, added, male, weight, none, do.call(rbind, lapply(wood, function(f) judge("trees", lm(f, data = trees)))), do.call(rbind, lapply(dust, function(f) judge("air", lm(f, data = air)))))
write.csv(models, "models.csv", row.names = FALSE)
print(models)

# Are these the numbers of the course?
# The course's own R code gave the printed numbers; the BioLang program compares with them.
