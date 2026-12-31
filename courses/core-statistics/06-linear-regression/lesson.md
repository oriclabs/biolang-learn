# A straight line through the dots, and when not to draw one

**The question.** In 1973 the police of the 50 US states counted arrests. Do states with many assaults have many
murders too, and how many more?

**Why it matters.** A line turns a cloud of dots into two numbers: where it starts and how steep it is. With them you can
say how much *y* goes up for each step of *x*. But a computer draws a line through any cloud, straight or not.

**The goal.** Fit a line, check it by four pictures, read its numbers, and meet a case where the line is wrong.

## What you will learn

- What the slope and the intercept say.
- What R squared tells, and what it does not.
- How the diagnostic pictures show a bend.
- Why a small p-value does not mean that the model fits.

## Data

Arrests for murder, assault and robbery in 100,000 people of each US state in 1973, and the share of people in towns. For the same
states: income, life expectancy, share of high school graduates, days with frost and more.

## Step: Do assaults and murders go together?

Each dot is a state. The more assaults, the more murders, with a fair amount of scatter.

## Step: Does a straight line fit?

- In the **residual plot** the red line follows the dots. It should be near 0 and level, and it is, roughly.
- The **Q-Q plot** leaves the line a little at the top: a few states have more murders than expected.
- The **location-scale plot** climbs a little on the left. The scatter grows with the number of assaults at first.
- No state has a large **Cook's distance**. Arizona has the largest, 0.13.

Not perfect, but good enough for a line.

## Step: What is the line, and is its slope real?

    murder = 0.63 + 0.042 x assault

For every 100 more arrests for assault there are about 4 more for murder. The slope's p-value is 2.6e-12.

**R squared** is 0.64: the line explains 64% of the variation between states. The rest is scatter around it.

`lm_predict` tells what to expect for a new state, with the range for a single one. At 200 assaults that is 9 murders,
but anything from 3.6 to 14.4 would be no surprise.

> A simple linear regression showed that the assault rate predicts the murder rate of US states (slope 0.042,
> F = 86.5 with 1 and 48 degrees of freedom, p = 2.6e-12).

It does not say that assaults cause murders. Both may have the same cause.

## Step: Do people live shorter where murder is common?

The course's first exercise. Yes: life expectancy falls by 0.28 years for each further murder in 100,000 people, and
the line explains 61%. Murders alone cannot shorten the average life by years. They stand for other things, such as
poverty.

## Step: Do cold states have more graduates?

The second exercise is a trap. The slope has p = 0.009, which looks like a finding. Look at the residual plot: the red line
goes down and up again. The dots do not follow a straight line at all, so the numbers of the line mean nothing.

This is called a **misspecified** model. The way out is another model, not another p-value.

## Step: Are these the numbers of the course?

14 numbers that the course prints, beside ours. All agree. For the last exercise the course prints none, on purpose.

## Common mistakes

- **Reporting p and R squared without a look at the residuals.**
- **Reading the line beyond the data.** Nobody knows what happens at 1,000 assaults.
- **Turning the line round.** The line of murder on assault is not the line of assault on murder. See exercise 3.
