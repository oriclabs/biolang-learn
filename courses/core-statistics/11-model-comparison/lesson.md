# Which model is the best one? Backwards elimination by Akaike's criterion

**The question.** Several models fit your data. Which one do you keep?

**Why it matters.** A model with more terms always fits the data better, even if the extra terms are nonsense. You need a rule
that weighs the fit against the number of terms.

**The goal.** Start with the full model, drop one term at a time, keep what the AIC wants, and then let the program do
the same alone.

## What you will learn

- What Akaike's information criterion (AIC) is, and how to compare two of them.
- How backwards stepwise elimination works, by hand and by program.
- Why R's `AIC()`, R's `step()` and Python give three different numbers for one model.
- Why the winner is not the truth.

## Data

Twenty ladybirds: the weight of the female, the colour of the male, and the number of eggs she laid. Then the cherry trees
and London's air of the last lesson.

## Step: What decides how many eggs a ladybird lays?

Heavier females lay more eggs. The colour of the male seems to change little, and the two lines are close.

## Step: May the interaction go?

The AIC adds a penalty of 2 for each parameter to a measure of how badly the model fits. **Smaller is better**, and only the
difference between models of the same data means anything.

With the interaction 100.04, without it 99.20. It may go. The difference is small, though: below 2, both models are about equally good. Then
take the simpler one.

## Step: May one of the two go?

Drop the weight and the AIC jumps to 118.71: no. Drop the male and it falls to 97.53: yes.

## Step: May the last one go?

Without the weight only the mean is left, `eggs ~ 1`, with 117.22. So the weight stays, and the best model is a single line.

## Step: Can the program do it alone?

The rule fits in a few lines: try every allowed loss, take the best one, repeat until nothing gets better. An
interaction must go before its parts.

- **Trees:** the interaction stays. Its loss would cost 21 points.
- **Air:** first the rain goes, then the temperature. Wind, location and their interaction stay.

R has `step()` for this. Its numbers look different, because it leaves out a constant that is the same for all models of one
data set. Python's statsmodels does not count the spread of the residuals as a parameter, so its AIC is 2 smaller than that of R. The
differences between models are the same in all three, and only these count. The table shows both of R's forms.

## Step: Are these the numbers of the course?

17 numbers that the course prints, beside ours. All agree.

## Common mistakes

- **Comparing the AIC of different data.** If a missing value drops a row in one model, or you take a logarithm of the outcome, the
  numbers cannot be compared.
- **Trusting the p-values of the winner.** The model was chosen because it fits these data. Its p-values are too good. New data are the
  honest test.
- **Letting the program think for you.** If you know that something matters, keep it, whatever the AIC says.
