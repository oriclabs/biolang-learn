"""The lesson in pandas and statsmodels, written by us. Run from the lesson's folder, with data/ beside it."""
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats


def logistic(formula, rows):
    return smf.glm(formula, rows, family=sm.families.Binomial()).fit()


# Is the deviance small enough?
people = pd.read_csv("data/diabetes.csv")
full = logistic("test_result ~ glucose * diastolic", people)
print(stats.chi2.sf(full.deviance, full.df_resid))

# What does the AIC say?
print(full.aic)


# Which terms may go?
def judge(what, formula, rows):
    m = logistic(formula, rows)
    return {"model": f"{what}: {formula.replace(' ', '')}", "deviance": m.deviance, "df": m.df_resid, "aic": m.aic, "fit_p": stats.chi2.sf(m.deviance, m.df_resid), "mcfadden": 1 - m.deviance / m.null_deviance}


models = [judge("diabetes", f"test_result ~ {t}", people) for t in ("glucose + diastolic + glucose:diastolic", "glucose + diastolic", "glucose", "diastolic")]

# How much does it explain?
print(models[1]["mcfadden"])

# How well do buds and cultivar tell where aphids sit?
roses = pd.read_csv("data/aphids.csv")
models += [judge("aphids", f"aphids_present ~ {t}", roses) for t in ("buds + cultivar", "cultivar", "buds")]
pd.DataFrame(models).to_csv("models.csv", index=False)
print(pd.DataFrame(models))

# Are these the numbers of the course?
# The course's own code gave the printed numbers; the BioLang program compares with them.
