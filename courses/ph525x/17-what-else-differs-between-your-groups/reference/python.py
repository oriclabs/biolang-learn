"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import warnings

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdata.conversion import SimpleConverter
from rdata.parser import parse_file
from scipy.stats import chi2_contingency, f, f_oneway, norm, ttest_ind

plt.rcParams.update({"svg.hashsalt": "lesson", "svg.fonttype": "none", "font.family": "Arial"})


class RandomR:
    """The random numbers of R's set.seed(seed): the same generator as NumPy's MT19937, begun as R begins it."""

    def __init__(self, seed):
        words = []
        for i in range(50 + 625):
            seed = (69069 * seed + 1) % 2**32
            words.append(seed)
        self.bits = np.random.MT19937()
        self.bits.state = {"bit_generator": "MT19937", "state": {"key": np.array(words[51:], dtype=np.uint32), "pos": 624}}

    def uniform(self, size):
        """R's runif()."""
        return self.bits.random_raw(size) * 2.3283064365386963e-10

    def normal(self, size):
        """R's rnorm(): two random numbers for each, sent through the normal quantiles."""
        u = self.uniform(2 * size)
        return norm.ppf((np.floor(2**27 * u[::2]) + u[1::2]) / 2**27)


def pairs(cell):
    """The names and values of an R pairlist."""
    while cell is not None and cell.info.type.name == "LIST":
        name = cell.tag if cell.tag.value is not None else cell.tag.referenced_object
        yield name.value.value.decode(), cell.value[0]
        cell = cell.value[1]


def expression_set(path):
    """The values and the sample table of a Bioconductor ExpressionSet: the parts the rdata package can turn into Python."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parts = dict(pairs(parse_file(path).object.value[0].attributes))
        env = parts["assayData"].value
        cells = [env.frame, *(env.hash_table.value if env.hash_table.info.type.name == "VEC" else [])]
        exprs = next(v for cell in cells for name, v in pairs(cell) if name == "exprs")
        return SimpleConverter().convert(exprs).to_pandas(), SimpleConverter().convert(parts["phenoData"]).data


def r_objects(path, *names):
    """Some of the objects of an R data file; the rdata package can't turn all of this one into Python."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found, cell = {}, parse_file(path).object
        while cell is not None and cell.info.type.name == "LIST":
            name = cell.tag.value.value.decode()
            if name in names:
                found[name] = SimpleConverter().convert(cell.value[0])
            cell = cell.value[1]
        return [found[name] for name in names]


def turned(v):
    """The sign of a component means nothing: here its first sample is positive."""
    return v * np.sign(v[..., :1])


def picture(file, draw, size=(5.25, 5.25)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    draw(ax)
    fig.savefig(file)


def dots(ax, values, ylabel, **options):
    ax.plot(range(1, len(values) + 1), values, "o", color="black", fillstyle="none")
    ax.set(xlabel="component", ylabel=ylabel, **options)


# Compare admissions of men and women.
admissions = pd.read_csv("data/admissions.csv")
admissions["admitted"] = admissions.Number * admissions.Percent / 100
men, women = (admissions[admissions.Gender == g].reset_index() for g in (1, 0))
chi = chi2_contingency([[g.admitted.sum(), (g.Number - g.admitted).sum()] for g in (men, women)]).pvalue
print("admitted: {:.1f}% of the men, {:.1f}% of the women, p-value {:.1e}".format(*(g.admitted.sum() / g.Number.sum() * 100 for g in (men, women)), chi))

# Compare them major by major.
applied = [g.admitted / g.admitted.sum() * 100 for g in (men, women)]  # the course's share: of the admitted, not of those who applied


def two_groups(x, ys, **options):
    def draw(ax):
        for y, colour, name in zip(ys, ("blue", "red"), ("Male", "Female")):
            ax.plot(x, y, "o", color=colour, label=name)
        ax.legend()
        ax.set(**options)
    return draw


picture("easy_majors.svg", two_groups((men.Percent + women.Percent) / 2, applied, xlabel="percent that gets in the major", ylabel="percent that applies to major"))
WIDE = 70
narrow = round(WIDE * women.Number.sum() / men.Number.sum())


def people(group):
    """The major of every person and whether they were admitted; the admitted ones first."""
    yes = (group.Number * group.Percent / 100).round().astype(int)
    return [(np.repeat(True, a), np.repeat(False, n - a), major) for major, a, n in zip(group.Major, yes, group.Number.round().astype(int))]


def block(ax, inside, majors, across, left, up):
    for colour, chosen in (("C2", inside), ("C1", ~inside)):
        for k in np.flatnonzero(chosen):
            ax.text(left + 1 + k % across, up + 1 + k // across, majors[k], color=colour, fontsize=5, ha="center", va="center")
    return -(-len(inside) // across)


def crowd(file, draw):
    fig, ax = plt.subplots(figsize=(10.5, 5.25), layout="constrained")
    height = draw(ax)
    ax.axvline(WIDE * 1.05, color="black", linewidth=1)
    ax.set(xlim=(-2, WIDE * 1.1 + narrow + 3), ylim=(-1, height + 1))
    ax.set_xticks([WIDE / 2, WIDE * 1.1 + narrow / 2], ["Male", "Female"])
    fig.savefig(file)


sides = (people(men), WIDE, 0), (people(women), narrow, WIDE * 1.1)


def together(ax):
    heights = []
    for groups, across, left in sides:
        inside = np.concatenate([g[0] for g in groups] + [g[1] for g in groups])
        majors = np.concatenate([np.repeat(g[2], len(g[i])) for i in (0, 1) for g in groups])
        heights.append(block(ax, inside, majors, across, left, 0))
    ax.set_yticks([])
    return max(heights)


def by_major(ax):
    up, middles = 0, []
    for i in range(6):
        height = max(block(ax, np.concatenate(groups[i][:2]), np.repeat(groups[i][2], sum(map(len, groups[i][:2]))), across, left, up) for groups, across, left in sides)
        middles.append(up + (height + 1) / 2)
        up += height + 1
        if i < 5:
            ax.axhline(up, color="black", linewidth=1)
    ax.set_yticks(middles, men.Major)
    return up


crowd("people.png", together)
crowd("people_by_major.png", by_major)
picture("by_major.svg", two_groups(men.Major, (men.Percent, women.Percent), xlabel="major", ylabel="percent"))
print(f"men less women, mean of the six majors: {(men.Percent - women.Percent).mean():.1f}%")

# Compare two groups of people, and two years.
values, info = expression_set("data/GSE5859.rda")
info["date"] = pd.to_datetime(info.date, unit="D")
eth, year = info.ethnicity.astype(str).to_numpy(), info.date.dt.strftime("%y").to_numpy()
print(pd.crosstab(year, eth).to_string())
values = values[~values.index.str.contains("AFFX")]


def compare(one, two):
    a, b = values.to_numpy()[:, one], values.to_numpy()[:, two]
    return a.mean(axis=1) - b.mean(axis=1), ttest_ind(a, b, axis=1).pvalue


results = compare(eth == "ASN", eth == "CEU"), compare((eth == "CEU") & (year == "02"), (eth == "CEU") & (year == "03"))
fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained", sharex=True, sharey=True)
for ax, (dm, p), title in zip(axes, results, ("Populations", "2003 v 2002")):
    ax.plot(dm, -np.log10(p), "o", color="black", fillstyle="none", rasterized=True)
    ax.set(title=title, xlabel="Effect size", ylabel="−log10(p-value)", xlim=(-2.2, 2.2))
fig.savefig("volcanoes.png")
sure = [(p * len(p) < 0.05).sum() for _, p in results]
print(f"{len(values)} genes; after Bonferroni's correction {sure[0]} differ between the populations, {sure[1]} between the years")

# Clean the samples and find their sex.
twins = np.argwhere(np.triu(np.abs(np.corrcoef(expression_set("data/GSE5859.rda")[0].T)) > 0.9999, 1))[0]
print(f"samples {twins[0] + 1} and {twins[1] + 1} are the same")
keep = np.arange(len(eth)) != twins[1]
eth, year, date = eth[keep], year[keep], info.date[keep]
y = values.loc[:, keep]
y = y.sub(y.mean(axis=1), axis=0)
annotation, = r_objects("data/GSE5859Subset.rda", "geneAnnotation")
on_y = y.index.isin(annotation.PROBEID[annotation.CHR == "chrY"])
chry = y[on_y].mean().to_numpy()
picture("sex.svg", lambda ax: (ax.hist(chry, np.arange(-6, 7) / 10, color="lightgrey", edgecolor="black"), ax.set(xlabel="mean of the genes on chromosome Y", ylabel="samples")))
sex = np.where(chry < 0, "F", "M")
print(f"{on_y.sum()} genes on chromosome Y; {(sex == 'F').sum()} women and {(sex == 'M').sum()} men")

# Look at all samples at once.
n = y.shape[1]
_, d, vt = np.linalg.svd(y.to_numpy(), full_matrices=False)
v = turned(vt)


def correlations(ax):
    drawn = ax.imshow(np.corrcoef(y.T), cmap="RdBu_r", vmin=-1, vmax=1, origin="lower", extent=(0.5, n + 0.5, 0.5, n + 0.5))
    plt.colorbar(drawn, shrink=0.8)
    ax.set(xlabel="samples", ylabel="samples")


picture("correlations.svg", correlations)
d0 = np.linalg.svd(RandomR(1).normal(y.size).reshape(n, len(y)), compute_uv=False)
noise, explained = d0**2 / (d0**2).sum(), d**2 / (d**2).sum()
picture("explained_null.svg", lambda ax: dots(ax, noise, "share of the variability", ylim=(0, 0.25)))
picture("explained.svg", lambda ax: dots(ax, explained, "share of the variability"))
print(f"the first component holds {explained[0] * 100:.1f}%, of independent data {noise[0] * 100:.2f}%; {np.argmax(explained <= noise[0])} components lie above that")


def components(groups):
    def draw(ax):
        for name in np.unique(groups):
            ax.plot(*v[:2, groups == name], "o", label=name)
        ax.legend()
        ax.set(xlabel="PC1", ylabel="PC2")
    return draw


picture("map_populations.svg", components(eth))
picture("map_years.svg", components(year))

# Ask which components follow the month.
month = date.dt.strftime("%y%m").to_numpy()
months = np.unique(month)
fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.5), layout="constrained")
for ax, component in zip(axes.flat, v):
    ax.boxplot([component[month == m] for m in months], whis=(0, 100), medianprops={"color": "black"})
    ax.plot(np.searchsorted(months, month) + 1, component, "o", color="C2", fillstyle="none", markersize=3)
    ax.set_xticks(range(1, len(months) + 1), months, rotation=90)
fig.savefig("months.png")
p = len(months)
F = np.array([f_oneway(*(component[month == m] for m in months)).statistic for component in v])
r2 = 1 - (n - 1) / (F * (p - 1) + n - p)
picture("month_r2.svg", lambda ax: dots(ax, r2, "adjusted R²"))
picture("month_f.svg", lambda ax: (dots(ax, np.sqrt(F), "square root of F"), ax.axhline(np.sqrt(f.ppf(0.995, p - 1, n - 1)), color="black")))
# The last component is empty, since every gene was centred: what is left there is rounding.
limit = f.ppf(0.995, p - 1, n - p)
follow = (F[:-1] > limit).sum()
print(f"{p} months; they explain {r2[0] * 100:.0f}% of the first component; {follow} of {n - 1} components follow the month")

# Save the results.
pd.DataFrame({"major": men.Major, "men": men.Percent, "women": women.Percent, "men_applied": applied[0], "women_applied": applied[1]}).to_csv("majors.csv", index=False)
pd.DataFrame({"component": range(1, 21), "explained": explained[:20], "independent": noise[:20], "r2": r2[:20], "f": F[:20]}).to_csv("components.csv", index=False)
pd.DataFrame({"sample": y.columns.str.removesuffix(".CEL.gz"), "year": "20" + year.astype(object), "population": eth, "sex": sex, "chrY": chry, "PC1": v[0], "PC2": v[1]}).to_csv("samples.csv", index=False)
pd.DataFrame([("p-value of admission", chi), ("genes between populations", sure[0]), ("genes between years", sure[1]), ("components that follow the month", follow), ("limit of F", limit)], columns=["what", "value"]).to_csv("answers.csv", index=False)
print("saved majors.csv components.csv samples.csv answers.csv")
