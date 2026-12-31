# So many out of so many: logistic regression for proportions

**The question.** In January 1986 the space shuttle Challenger broke apart after a start at 31 degrees Fahrenheit. Six rubber rings sealed its
boosters. Could the 23 flights before have warned?

**Why it matters.** 3 of 20 seeds, 17 of 200 cells, 5 of 6 seals: a proportion is a count of successes among trials. 1 of 2 and 100 of 200
are both one half, but the second says much more. A good model knows that.

**The goal.** Fit a logistic regression to proportions, draw its curve, and use it for predictions.

## What you will learn

- How to give a model the successes and the trials.
- Why the bare proportion is not enough.
- How to predict with an interval, and when not to believe it.
- How to read an interaction in a logistic model.

## Data

The number of damaged seals on 23 flights with the temperature at the start; 62 rats that pressed one of two levers 20 times each or so; and 90 plates
of stem cells, with the number of cells that carry a marker.

## Step: When did the seals of the shuttle fail?

The colder, the more damage. All flights below 65 F had at least one damaged ring. But the coldest was at 53.

## Step: How does the model know how many there were?

Name the column with the number of trials: `{trials: "total"}`. The outcome is then the number of damaged seals. In R you write
`cbind(damage, intact)`.

Each degree more multiplies the odds of a damaged ring by exp(-0.216) = 0.81. The temperature matters (p = 0.00005).

## Step: What was to be expected at 31 degrees?

The model says 0.993: nearly every ring damaged. Its interval goes from 0.84 to 1.

But 31 degrees is far outside the data. The curve there is the shape of the model, not something that anybody saw. Still, there was
every reason not to fly.

## Step: Which rats press the right lever?

The course's exercise. Older rats do better. Stress has opposite effects: stressed females press right more often, stressed males
less often. That is what the interaction says, -1.44 with p = 8e-9.

With an interaction you cannot give one number for the effect of stress. Exercise 3 works out the two.

## Step: What does the growth factor do to stem cells?

The course gives no answer to this exercise. Here is ours. Only the count of cells with the marker, out of all cells, fits a logistic
regression. The mean intensity is a measurement between 0 and 1, not a share of trials.

The share grows with time, and it is higher with more growth factor.

## Step: Are these the numbers of the course?

20 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Giving the model only the proportion.** It cannot know how many trials are behind it, and its errors are wrong. BioLang
  refuses it, R warns.
- **Forgetting that trials belong together.** Twenty presses of one rat are not twenty rats. If the rats differ more than chance
  allows, the residual deviance is well above its degrees of freedom. Here it is 60 for 57.
- **Trusting a curve far from the data.**
