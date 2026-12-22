# How much does one thing tell about another?

**The question.** Older people score lower on a test of thinking. Taller people weigh more. How well does one number
predict the other, and how sure can you be?

**Why it matters.** A straight line is the simplest model in science. It summarizes a cloud of points in two numbers, it
makes predictions, and it can be tested. It can also mislead, if you never look at what it leaves out.

**The goal.** Follow the sixth chapter of OpenIntro's biostatistics book: fit a line, check it, test its slope, and
predict with it.

## What you will learn

- What the slope and the intercept say, and what they don't.
- How the residuals show whether a line was a good idea.
- How a single point can turn a line around.
- Why a t-test is a regression in disguise.
- Why predicting one person is so much harder than predicting an average.

## Data

| File | What it holds |
|---|---|
| `prevend.samp.csv` | Age and thinking test (RFFT) of 500 adults in Groningen, the PREVEND study |
| `nhanes.samp.adult.500.csv` | Height and weight of 500 adults in the United States |
| `wdi.2011.csv` | Infant mortality and sanitation in 165 countries, 2011 |
| `census.2010.csv` | Infant mortality and doctors in the US states, 2010 |
| `frog.csv` | Body size and egg clutches of frogs |
| `bdims.csv`, `bac.csv`, `husbands_wives.csv` | Body measurements, beer and blood alcohol, couples |
| `orange_guppies.Rdata`, `cats.csv` | Guppies and cats |
| `murders.csv`, `starbucks.csv`, `helmet.csv` | Cities, food, neighbourhoods |

## Step: Draw the points first.

A line fits only some clouds of points. Four conditions should hold:

1. **Linear.** The points follow a straight trend.
2. **Constant spread.** They scatter equally along the whole line.
3. **Independent.** One point says nothing about the next.
4. **Normal residuals.** You can check this after fitting.

The frogs fail the second. Large frogs vary far more in clutch volume than small ones.

The Ruff Figural Fluency Test, RFFT, asks people to draw as many different designs as they can. Among these 500 adults the
score falls with age, roughly along a line.

## Step: Fit the line with the smallest squares.

The vertical distance from a point to the line is its **residual**: observed minus predicted. The **least squares line** makes
the sum of the squared residuals as small as possible.

predicted RFFT = 137.55 − 1.26 × age

You can get it from five numbers alone. The slope is r × (SD of y) / (SD of x), and the line passes through the two means.

Three people are marked in the plot. The 40-year-old (+) scored 38 points more than predicted, the 56-year-old (star) 5 more, the 77-year-old (triangle) 13 fewer.

**Read the slope with care.** Each year of age goes with 1.26 points less *on average*. These are different people measured once, so
the line does not show that ageing lowers the score. And 137.55 is the prediction for a newborn, which means
nothing: these people were 36 to 81. Never use a line outside the range of its data.

For height and weight the line is −57.74 + 0.839 × height. An adult of 5 feet 11 inches is predicted to weigh 93.5 kg, or 206 lb.

## Step: Look at what the line leaves over.

Plot the residuals against the predictions. If the line is right, they scatter around zero without a pattern.

The three made-up examples show what to look for: no pattern on the left, a curve in the middle, and a spread that grows on the right.

For the RFFT the spread is a little smaller at low predicted scores. For weight, the largest residuals all lie above the
line: the model misses the heaviest people.

## Step: Check that the residuals are normal.

The histogram should follow the normal curve, and the points of the probability plot should follow the line.

The RFFT residuals are close to normal. Those of weight have a long upper tail. In a sample of 500 that does
little harm to the slope, but a prediction for one person would be off.

## Step: Measure how much the line explains.

RFFT scores have a variance of 750.52. Around the line only 536.62 remain. The line explains the rest:

R² = (750.52 − 536.62) / 750.52 = 0.285

With one predictor this is the correlation squared: (−0.534)² = 0.285. For weight and height R² is only 0.168.

R² does not say whether a line is the right shape. A curve can have a high R², and a real effect a low one.

## Step: Put two groups on a line.

The predictor can also be a category. Take infant mortality in countries where at least half the people have good sanitation
(1), and in the others (0). Mortality is strongly skewed, so the model uses its logarithm.

log mortality = 4.018 − 1.681 × access

The intercept is the mean of the low group. The slope is the *difference* between the two means. Going back from logarithms, that is
55.6 deaths per 1,000 births against 10.4, less than a fifth.

The residual plot shows a problem: the countries with good access vary much more. A later step deals with it.

## Step: Watch for a point that turns the line.

Do states with more doctors have lower infant mortality? With the District of Columbia (red) the line goes *up*. Without it, *down*.

DC has 807 doctors per 100,000 people, far more than any state. Such an extreme x gives a point **leverage**. Because it also lies away from
the trend of the others, it is **influential**: it changes the line.

Don't drop a point only because it is inconvenient. Ask whether it is an error, and whether it belongs. DC is a
city with several large medical centres, not a state, and that is a reason to leave it out. Say so when you do.

Without DC the residuals look fine.

## Step: Test the slope.

Could the slope be zero in the whole population? Divide it by its standard error and compare with the t-distribution, with
n − 2 degrees of freedom.

| | Slope | Standard error | t | p |
|---|---|---|---|---|
| Doctors, 50 states | −0.0068 | 0.0028 | −2.40 | 0.021 |
| Age and RFFT | −1.261 | 0.090 | −14.09 | < 0.001 |

States with more doctors do have somewhat lower infant mortality. But R² is 0.107, so other things matter more, and the
data can't tell what 100 extra doctors would *do*.

The 95% interval for the slope of age is −1.44 to −1.09 points per year.

## Step: Find the t-test inside the line.

The slope for sanitation is a difference of two means. So testing the slope *is* the t-test with a pooled SD: the same t = −12.72, the same 161 df,
the same p.

That test assumes an equal spread, and here the spread is not equal. Welch's test does not need it: t = −17.36 with 155.82 df. The
conclusion stays the same.

## Step: Predict an average and a new person.

What does the line say about people aged 60? The prediction is 61.9 points. There are two questions, with two answers:

- **The average of all 60-year-olds**: 59.6 to 64.1 (solid red lines, a **confidence interval**).
- **The next 60-year-old you meet**: 16.3 to 107.5 (dashed, a **prediction interval**).

More data narrows the first. It hardly helps the second, because people simply differ.

Both bands are narrowest at the mean age, 54.8.

(The book works with rounded numbers and gets 61.95. The upper end it prints, 107.68, should then be 107.48.)

## Step: Practise on judging a plot.

Now the book's exercises, with our own random numbers. Look first, then read on.

- **The first six.** (b) and (e) are strong and linear. (c) is linear but weak. (a) and (d) are strong but curved, so no line. (f) shows nothing.
- **The next six.** (c) is strong and linear, (f) moderate, (e) and (d) weak. (a) and (b) need a curve.
- **Two lines.** Imagine their residuals. (a) scatters evenly. (b) narrows to the right.
- **Two sets of residuals.** (a) fans out and (b) bends. A line fits neither.
- **Outliers.** In both rows, (a) has a point far to the side that pulls the line away: −0.74 in place of −1.92 in the first row, 1.67 in place of 3.08 in the second. In the first
  row (b) also lies far out, but on the trend, and changes almost nothing. In the second it does not, and tilts the line to 3.81. The
  outliers (c) are in the middle of x and hardly move the slope.

## Step: Practise on fitting a line.

- **Height by shoulder girth**: 105.8 + 0.604 × girth, R² = 0.443. In inches the slope would be 2.54 times as large, and the correlation the same.
- **Weight by hip girth**: strong and positive, r = 0.763.
- **Murders by poverty** in 20 cities: 2.56 more per million for each percentage point, r = 0.840.
- **Cats**: 4.03 g more heart per kg of body, r = 0.804.
- **Guppies**: length = 470.7 + 3.92 × height, R² = 0.718. (The book gives centimetres. A length of 1,261 can't be that for a fish of a few centimetres, so the lesson
  leaves the unit out.)
- **Carbohydrates** by calories at Starbucks: the spread grows with the calories.
- **Protein** by calories: two kinds of food, and one line that fits neither.
- **Helmets**: neighbourhoods with more reduced-fee lunches have fewer riders with helmets, r = −0.849.

The last lesson's groups fit on a line too. Diamonds: price per point = 44.51 + 12.30 × (1 if 1 carat). Chicks: weight = 44.99 + 0.15 × (1 if transgenic).

## Step: Practise on tests and predictions.

- **Orange spots.** Females prefer orange males. More orange goes with more genetic variety, p = 0.006, but the residuals have a long tail and the trend is slight.
- **Weight by height** of 507 active people: 1.02 kg per cm, 95% interval 0.93 to 1.10.
- **Beer**: each can goes with 0.018 g/dL more alcohol in the blood, p < 0.001. The cans were assigned at random. In a bar people drink at their own pace, and the
  link would be weaker.
- **Couples' heights**: p < 0.001, but R² is only 0.09. Knowing his height tells you little about hers.
- **Couples' ages**: the slope is 0.911. Is it 1, the same difference at every age? Test against 1 rather than 0: t = −3.43, p = 0.0008. It is not.

The table holds three more predictions. A man of 55 probably has a wife aged 44 to 60.

## Common mistakes

- **Fitting before looking.** Every bad line on this page has an equation too.
- **Predicting outside the data.** A one-year-old's shoulders say nothing on a line made from adults.
- **"Leads to".** A slope from observations is a link, not an effect.
- **Judging a model by R² alone.**
- **Using the narrow interval for one person.** It is about the average.
- **Deleting outliers without a reason,** or without saying so.

## Your own data

`lm(x, y)` gives the slope, intercept, R² and p-value. `lm("y ~ x", table)` does the same for the columns of a table. Then plot the residuals, always. The function `fit` in
this lesson adds the residuals and the interval of the slope, and `at` predicts.

## Exercises

1. The line for helmets is 47.49 − 0.5386 × lunches. In one neighbourhood 40% of the children get a reduced-fee lunch and 40% of the riders wear a helmet. What is its residual?
2. The slope of the RFFT by age is −1.2614, with a standard error of 0.0895 from 500 people. What is the 99% interval?
3. Give the 95% prediction interval for the RFFT score of a person aged 45. The mean age is 54.82, its SD 11.60, and the SD of the residuals 23.19.
