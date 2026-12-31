# Several predictors in one model: what each adds, and the small models hidden inside

**The question.** Fine dust in London's air: does it depend on the place, the wind, the temperature, the rain, or on all
of them?

**Why it matters.** Real things have several causes at once. A linear model takes them all together, numbers and groups
mixed, and tells you what each one adds.

**The goal.** Fit a model with four predictors and one interaction, drop what adds nothing, and see that the regression
line, the ANOVA and the plain mean are all small cases of the same model.

## What you will learn

- How to write a model with several predictors.
- How to read its coefficients and its tests.
- Why a t-test, an ANOVA and a regression line are the same thing.
- What to look for when the pictures warn you.

## Data

Air in inner and outer London, one row for each day of 2019 and each place: 730 rows with PM2.5 (fine dust, in micrograms per cubic metre),
temperature, rain and wind. The course notes that some of the values are simulated. For the exercise, 31 felled cherry trees with girth, height and volume.

## Step: What moves with the dust in London's air?

Inner London has more dust. The wind goes along with less of it, in two bands, one for each place. Temperature and rain
hardly correlate with the dust, or with anything else here: r stays between -0.02 and 0.05. That is good news, because
predictors that move together are hard to tell apart.

## Step: Which terms does the full model need?

The formula says it all: `pm2_5 ~ avg_temp + location + rain_mm + wind_m_s + wind_m_s:location`. The last term lets the
wind have a slope of its own in each place.

Two tables answer two questions:

- **Coefficients:** how much each thing changes the dust while the others stay as they are. Rain: -0.03, with p = 0.56.
- **Analysis of variance:** how much each term explains after the terms before it. The interaction is clear
  (p = 1.6e-27), so location and wind both stay, whatever their own p-values are.

The temperature shows why the order matters. It has p = 0.025 in the second table, where it comes first, and p = 0.19 in the first
table, where everything else is already known.

## Step: Without the rain

Dropping the rain hardly changes the other coefficients. The equation in outer London, for example:

    dust = 18.14 - 2.07 + 0.010 x temperature - (0.286 + 0.429) x wind

So wind clears the air more in outer London: 0.72 for each m/s, against 0.29 in the centre.

## Step: Which simple models are inside it?

Take away terms one by one, and you meet old friends:

- Without the interaction: two parallel lines.
- Only the wind: one regression line.
- Only the location: an ANOVA. The base is the mean of inner London, the coefficient is the distance to the mean of outer
  London.
- Nothing but `1`: the mean of all days, 14.887.

## Step: How much wood is in a tree?

The course's exercise. You can measure girth and height while the tree stands. Can you tell the volume of its wood? The interaction is
clear (p = 0.000007): the same extra height means more wood in a thick tree than in a thin one.

With it, the coefficient of height alone is negative, -1.30. That does not mean that taller trees have less wood. It is the
slope of the height for a tree of girth 0, which does not exist. Compare the pictures of the two models too: without the
interaction the residuals lie on a curve.

## Step: Are these the numbers of the course?

35 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Dropping a main effect while its interaction stays.** Keep the parts of an interaction that matters.
- **Reading a coefficient alone when there is an interaction.** It holds only where the other predictor is 0.
- **Adding predictors to raise R squared.** It always rises. See exercise 2.
