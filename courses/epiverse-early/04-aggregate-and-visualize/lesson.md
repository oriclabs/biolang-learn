# Draw an outbreak, and read what the curve says

**The question.** Is the outbreak growing? How fast? Whom does it hit, and when were they infected?

**Why it matters.** The *epidemic curve*, new cases by date, is the first picture anyone wants to see in an outbreak. Its shape tells how the disease spreads.

**The goal.** Follow the last episode of Epiverse-TRACE's early tasks: count cases by day, week and group, draw the curves, measure their growth, and work
back to the day of infection.

## What you will learn

- How to turn a list of people into counts, zeros included.
- How to draw epidemic curves for several groups.
- What peak, growth rate and doubling time mean.
- How the incubation period leads back to the exposure.

## Data

None. The program makes its own outbreak.

## Step: Simulate an outbreak.

Each case meets two people on average while infectious, and infects each with a chance of a half. So each case leads to one more on average, and luck decides what happens. Most such outbreaks die
out after a few cases. This one reaches 1,007 cases, and 139 deaths.

The course uses the R package `simulist`. It draws R's random numbers, which other languages can't repeat. So we wrote a small simulation with simple random numbers of its own. The
numbers differ from the course's, but BioLang, R and Python have exactly the same outbreak.

## Step: Count the cases of each day.

Counting is easy. The zeros are the hard part. On 41 of 313 days nobody fell ill. If you only count the dates in the list, these days disappear, and the curve looks higher than it was.

The highest count is 12, on June 18 and again on June 20. The program prints the first.

## Step: Count by week.

Days jump up and down. Weeks are calmer, and every week has one weekend. We use ISO weeks, which start on Monday. That is why January 1, 2023, a Sunday, belongs to the last week of 2022.

## Step: Count groups apart.

Two sexes and three case types make six groups. Each gets all 46 weeks, even those without a case: 276 rows. Then all groups share the same dates, and you can compare them.

## Step: Count two dates every two weeks.

The same list can be counted by onset and by the date of death. Deaths come later and are fewer.

Periods of two weeks need a starting point. `incidence2` counts from January 1, 1970, so we do too.

## Step: Draw the epidemic curve.

BioLang 1.9.2 has no epidemic curve among its plots, so the program draws its own. An SVG picture is only text: a rectangle for each bar, with its place and size. You can use `curve` in your own programs as it is.

The bars touch, because time has no gaps. Say in the title or on the axis what one bar is: a day or a week.

## Step: Draw the groups.

Give each group its own panel if you want to compare shapes. Stack the groups if the total matters most. In a stack only the lowest group is easy to read, because only it starts at zero.

## Step: Describe a curve.

This is another outbreak, in which one case in five is a man. Three things describe a curve:

- **The peak.** 91 women in week 25, 30 men in week 22.
- **The time to the peak.** The men's comes three weeks earlier.
- **The growth.** At first the women's cases double every 5.9 weeks, the men's every 5.5.

So there are far more women, but both groups grow at about the same speed. A larger group isn't a faster one.

## Step: Fit the growth, with a band for its uncertainty.

A Poisson regression fits steady growth to the first 15 weeks. The yellow band is the 95% interval of the curve. It is relatively wider for the men, because there are fewer of them.

Don't extend the line. Growth slows when people change what they do, or when fewer are left to infect.

## Step: Add up the cases.

A cumulative curve can only rise. It is steep when the outbreak is fast, and flat when it ends. Use it for "how many so far", not for "is it getting better".

## Step: Work back to the exposure.

The *incubation period* is the time from infection to illness. For measles half fall ill within 12.5 days, and 95 of 100 between 8.3 and 18.8.

Suppose a disease takes 3 to 7 days, and many people fall ill after one event:

- The **first** case is probably one with a short incubation. Go back 3 days from it.
- The **last** case is probably one with a long incubation. Go back 7 days from it.

Between these two days, everyone may have been exposed. Now you know which meal to ask about.

## Step: Make the plot your own.

Colours, title and the form of the dates are options. Change them last.

## What the shape tells

| Shape | Likely cause | Example |
|---|---|---|
| One steep rise and a fall | One exposure, for a short time | A meal |
| A slow rise that stays high | One source that goes on | Dirty water |
| Several waves | From person to person | Measles, COVID-19 |
| Peaks at odd times | One source, now and then | A restaurant that sometimes serves bad food |

## Common mistakes

- **Leaving out the zeros.** Always fill in the days without a case.
- **Believing the last bars.** People who fell ill yesterday haven't been reported yet. Every growing outbreak seems to get better in its last week.
- **Counting by the date of the report.** It shows how the laboratory works. Use the date of onset.
- **Comparing numbers of cases between groups of different size.** Divide by the number of people first.

## Your own data

`epi_curve(cases, "date_onset", {interval: "week", group: "sex"})` takes your table. `interval` can also be `"day"`.

## Exercises

1. Seven people fell ill on March 4, 6, 6, 19, 20, 27 and 28, 2024. Count them by week. Which week has none?
2. Cases grow by a factor of exp(0.2) each week. After how many weeks have they doubled?
3. Measles takes 7 to 20 days to show. The first case is on May 20, the last on June 4. When were they exposed?
