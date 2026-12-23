"""The same questions with NumPy, pandas, SciPy and matplotlib, written by us."""
import warnings

import matplotlib
matplotlib.use("svg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdata.conversion import SimpleConverter
from rdata.parser import parse_file
from scipy.interpolate import make_smoothing_spline
from scipy.optimize import brentq
from scipy.stats import f, false_discovery_control, gaussian_kde, norm, t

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

    def below(self, n):
        """A whole number below n: as many random bits as n needs, again until they are below it."""
        need = int(n - 1).bit_length()
        while True:
            value = 0
            for _ in range(need // 16 + 1):
                value = value * 65536 + (int(self.bits.random_raw()) >> 16)
            value &= 2**need - 1
            if value < n:
                return value

    def sample(self, values, size):
        """R's sample(): what is drawn leaves the pool, and the last one takes its place."""
        pool, picked = list(values), []
        for left in range(len(pool), len(pool) - size, -1):
            k = self.below(left)
            picked.append(pool[k])
            pool[k] = pool[left - 1]
        return np.array(picked)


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


def smooth_at_end(x, y, df):
    """The end of the smoothing spline with df degrees of freedom: the trace of the matrix that turns y into the fit."""
    unit = np.eye(len(x))

    def fit(log_lam, y):
        return make_smoothing_spline(x, y, lam=10**log_lam)(x)

    log_lam = brentq(lambda l: sum(fit(l, e)[i] for i, e in enumerate(unit)) - df, -10, 5)
    return fit(log_lam, y)[-1]


def q_values(p):
    """Storey's q-values: the FDR times the share of true nulls, read from the p-values by a smoothing spline."""
    lambdas = np.arange(1, 20) * 0.05
    share = smooth_at_end(lambdas, np.array([(p >= l).mean() / (1 - l) for l in lambdas]), 3)
    return false_discovery_control(p) * min(share, 1)


def picture(file, draw, size=(7, 5)):
    fig, ax = plt.subplots(figsize=size, layout="constrained")
    draw(ax)
    fig.savefig(file)


# Look at the genes, the sexes and the months.
expression, info, annotation = r_objects("data/GSE5859Subset.rda", "geneExpression", "sampleInfo", "geneAnnotation")
expression = expression.to_pandas()
values, chr_ = expression.to_numpy(), annotation.CHR.fillna("").to_numpy(str)
info["date"] = pd.to_datetime(info.date, unit="D")
sex, month = info.group.to_numpy().astype(int), info.date.dt.month.to_numpy()
m, n = values.shape
print(pd.crosstab(sex, month).to_string())
centred = values - values.mean(axis=1, keepdims=True)


def regression(design, y=values):
    """The coefficients of every gene, their p-values and the residuals."""
    inverse = np.linalg.inv(design.T @ design)
    b = y @ design @ inverse
    rest = y - b @ design.T
    df = n - design.shape[1]
    sigma = np.sqrt((rest**2).sum(axis=1) / df)
    return b, 2 * t.sf(np.abs(b / (sigma[:, None] * np.sqrt(np.diag(inverse)))), df), rest, sigma


one = np.ones(n)
sex_design = np.column_stack([one, sex])
order = np.argsort(-regression(np.column_stack([one, month == 10]))[0][:, 1], kind="stable")
on_y = np.flatnonzero(chr_ == "chrY")
follow = [g for g in [*order[:25], *order[::-1][:25]] if g not in on_y]
random = [g for g in RandomR(1).sample(range(m), 50) if g not in follow and g not in on_y]
shown = np.array([*follow, *random, *on_y])
part = centred[shown]


def image(ax, cells, **options):
    ax.imshow(cells, cmap=options.pop("cmap", "RdYlBu_r"), aspect="auto", origin="lower", interpolation="nearest", **options)
    ax.set(xticks=[], yticks=[])


picture("genes.svg", lambda ax: (image(ax, part), ax.set_xticks(range(n), [f"{'F' if s else 'M'}{k}" for s, k in zip(sex, month)], rotation=90)))
print(f"the picture shows {len(shown)} genes: {len(follow)} that follow the month, {len(random)} at random, {len(on_y)} of chromosome Y")

# Test every gene as if nothing were wrong.
autosomal = ~np.isin(chr_, ["chrX", "chrY"])
ways = []


def report(way, dm, p, file, line=True):
    called = q_values(p) < 0.1
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
    axes[0].hist(p[autosomal], np.arange(21) / 20, color="lightgrey", edgecolor="black")
    axes[0].set(ylim=(0, 1300), xlabel="p-values of autosomal genes", ylabel="genes")
    axes[1].plot(dm, -np.log10(p), "o", color="black", fillstyle="none")
    for name, colour in (("chrX", "C2"), ("chrY", "C1")):
        axes[1].plot(dm[chr_ == name], -np.log10(p[chr_ == name]), "o", color=colour, label=name)
    if line:
        axes[1].axhline(-np.log10(p[called].max()), color="black", linewidth=1)
    axes[1].legend()
    axes[1].set(xlabel="Effect size", ylabel="−log10(p-value)")
    fig.savefig(file)
    found = [called.sum(), called[chr_ == "chrY"].sum(), called[chr_ == "chrX"].sum(), (p[autosomal] < 0.05).mean()]
    ways.append([way, *found])
    print(f"{way}: {found[0]} genes with a q-value below 0.1, {found[1]} on chromosome Y, {found[2]} on X; autosomal p-values below 0.05: {found[3] * 100:.1f}%")


b, plain, *_ = regression(sex_design)
report("t-test", -b[:, 1], plain[:, 1], "ttest.png")

# Put the month into the model.
b2, adjusted, *_ = regression(np.column_stack([one, sex, month == 10]))
print(f"gene 7635: difference {b[7634, 1]:.3f} with p-value {plain[7634, 1]:.4f}; with the month in the model {b2[7634, 1]:.3f} with p-value {adjusted[7634, 1]:.4f}")
report("month in the model", b2[:, 1], adjusted[:, 1], "month.png")


# Take the month out with ComBat.
def combat(y, batch, covariate):
    """Johnson, Li and Rabinovic 2007: the shift and the spread of each batch, drawn towards those of all genes."""
    batches = np.unique(batch)
    member = np.array([batch == k for k in batches], float)
    design = np.column_stack([*member, covariate])
    b, _, rest, _ = regression(design, y)
    usual = (b[:, : len(batches)] @ member.sum(axis=1) / n)[:, None] + np.outer(b[:, -1], covariate)
    pooled = np.sqrt((rest**2).mean(axis=1, keepdims=True))
    z = (y - usual) / pooled
    out = z.copy()
    for k in batches:
        x = z[:, batch == k]
        count, shift, spread = x.shape[1], x.mean(axis=1), x.var(axis=1, ddof=1)
        middle, tau2 = shift.mean(), shift.var(ddof=1)
        mean, var = spread.mean(), spread.var(ddof=1)
        a, scale = (2 * var + mean**2) / var, (mean * var + mean**3) / var
        gamma, delta = shift, spread
        while True:
            new_gamma = (tau2 * count * shift + delta * middle) / (tau2 * count + delta)
            new_delta = (((x - new_gamma[:, None]) ** 2).sum(axis=1) / 2 + scale) / (count / 2 + a - 1)
            change = max((np.abs(new_gamma - gamma) / np.abs(gamma)).max(), (np.abs(new_delta - delta) / delta).max())
            gamma, delta = new_gamma, new_delta
            if change < 1e-4:
                break
        out[:, batch == k] = (x - gamma[:, None]) / np.sqrt(delta)[:, None]
    return out * pooled + usual


b, combed, *_ = regression(sex_design, combat(values, month, sex))
report("ComBat", -b[:, 1], combed[:, 1], "combat.png")

# Look for what else differs.
fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.25), layout="constrained")
image(axes[0], part)
image(axes[1], np.corrcoef(centred.T), vmin=-1, vmax=1)
axes[1].set_xticks(range(n), sex)
axes[1].set_yticks(range(n), sex)
fig.savefig("genes_and_samples.svg")
by_date = np.argsort(info.date.to_numpy(), kind="stable")
day = info.date.dt.strftime("%m-%d").to_numpy()
places = np.arange(1, n + 1)


def dated(y, ylabel):
    def draw(ax):
        for k, name in ((6, "June"), (10, "October")):
            chosen = month[by_date] == k
            ax.plot(places[chosen], np.asarray(y)[by_date][chosen], "o", label=name)
        ax.legend()
        ax.set(xlabel="samples by date", ylabel=ylabel)
    return draw


picture("dates.svg", dated(info.date, "Date"))
u, d, vt = np.linalg.svd(centred, full_matrices=False)
v = turned(vt)
picture("first_component.svg", dated(v[0], "First PC"))
explained = d**2 / (d**2).sum()
picture("explained.svg", lambda ax: (ax.plot(places, explained, "o", color="black", fillstyle="none"), ax.set(xlabel="Principal component", ylabel="share of the variability")))
fig, axes = plt.subplots(3, 4, figsize=(10.5, 10.5), layout="constrained")
days = np.unique(day)
for ax, component in zip(axes.flat, v):
    ax.boxplot([component[day == k] for k in days], medianprops={"color": "black"})
    ax.set_xticks(range(1, len(days) + 1), days)
fig.savefig("days.svg")
print(f"{len(days)} days; the first component holds {explained[0] * 100:.1f}% of the variability, the first four {explained[:4].sum() * 100:.1f}%")

# Take the first components out.
b, p, *_ = regression(sex_design, (u[:, 4:] * d[4:]) @ vt[4:])
report("without four components", -b[:, 1], p[:, 1], "components_out.png", line=False)


# Estimate the hidden variables beside the sex.
def f_pvalues(y, full, null):
    rss1, rss0 = ((regression(x, y)[2] ** 2).sum(axis=1) for x in (full, null))
    df1, df2 = full.shape[1] - null.shape[1], n - full.shape[1]
    return f.sf((rss0 - rss1) / df1 / (rss1 / df2), df1, df2)


def local_fdr(p):
    """The chance that a gene is a null: pi0 times the null density over the density of the probit p-values, smoothed by a spline."""
    pi0 = min((p >= 0.8).mean() / 0.2, 1)
    x = norm.ppf(np.clip(p, 1e-8, 1 - 1e-8))
    sd = x.std(ddof=1)
    width = 1.5 * 0.9 * min(sd, np.subtract(*np.percentile(x, [75, 25])) / 1.34) * len(x) ** -0.2
    grid = np.linspace(x.min() - 3 * width, x.max() + 3 * width, 512)
    lfdr = np.minimum(pi0 * norm.pdf(x) / make_smoothing_spline(grid, gaussian_kde(x, width / sd)(grid))(x), 1)
    order = np.argsort(p, kind="stable")
    raised = np.empty_like(lfdr)
    raised[order] = np.maximum.accumulate(lfdr[order])
    return raised


def top(y, k):
    return np.linalg.svd(y, full_matrices=False)[2][:k].T


def sva(y, count, rounds=5):
    """Leek and Storey's surrogate variables: directions from the genes that follow them and not the sex, weighted again each round."""
    hidden, null = top(regression(sex_design, y)[2], count), one[:, None]
    for _ in range(rounds):
        with_sex = 1 - local_fdr(f_pvalues(y, np.hstack([sex_design, hidden]), np.hstack([null, hidden])))
        with_hidden = 1 - local_fdr(f_pvalues(y, np.hstack([null, hidden]), null))
        weights = with_hidden * (1 - with_sex)
        weighted = y * weights[:, None]
        hidden = top(weighted - weighted.mean(axis=1, keepdims=True), count)
    return hidden, weights


def count_hidden(y):
    """How many: components of the residuals that hold more than after shuffling each gene, 20 times (Buja and Eyuboglu 1992)."""
    rng = np.random.default_rng(1)

    def shares(rest):
        d2 = np.linalg.svd(rest, compute_uv=False)[: n - 2] ** 2
        return d2 / d2.sum()

    rest = regression(sex_design, y)[2]
    seen = shares(rest)
    beaten = sum(shares(regression(sex_design, rng.permuted(rest, axis=1))[2]) >= seen for _ in range(20)) / 20
    return (np.maximum.accumulate(beaten) <= 0.1).sum()


fig, axes = plt.subplots(2, 3, figsize=(10.5, 10.5), layout="constrained", width_ratios=[5, 1.5, 5])
weights = np.ones(m)
for i, row in enumerate(axes):
    image(row[0], part[:, by_date] * weights[shown, None])
    _, weights = sva(centred, 5, i + 1)
    direction = turned(top(centred * weights[:, None], 1).T)[0]
    image(row[1], weights[shown, None], cmap="Blues")
    for g in (0, 1):
        chosen = sex[by_date] == g
        row[2].plot(np.arange(n)[chosen], direction[by_date][chosen], "o", label=g)
    row[2].legend(loc="lower right")
    row[2].set(ylim=(-0.5, 0.5), ylabel="Surrogate variable")
    for ax in (row[0], row[2]):
        ax.axvline(11.5, color="black", linewidth=1)
        ax.set_xticks(range(n), day[by_date], rotation=90)
    row[2].text(0, 0.46, "June")
    row[2].text(12, 0.46, "Oct")
    print(f"after {i + 1}: a weight above one half for {(weights > 0.5).sum()} genes, for {(weights[on_y] > 0.5).sum()} of the {len(on_y)} on chromosome Y")
fig.savefig("iterations.svg")
count = count_hidden(values)
print(f"{count} surrogate variables")
hidden = turned(sva(values, count)[0].T).T
design = np.hstack([sex_design, hidden])
b, found, rest, sigma = regression(design)
df = n - design.shape[1]
# The course's own statistic, which leaves the correlation with the surrogate variables out of the standard error:
report("SVA as in the course", -b[:, 1], 2 * t.sf(np.abs(b[:, 1] * np.sqrt(df) / (2 * sigma)), df), "sva_course.png")
report("SVA", -b[:, 1], found[:, 1], "sva.png")
fig, axes = plt.subplots(1, 4, figsize=(10.5, 5.25), layout="constrained")
signal = np.outer(b[shown, 1], sex - sex.mean())
for ax, cells in zip(axes, (part, signal, b[shown, 2:] @ hidden.T, rest[shown])):
    image(ax, cells, vmin=-5, vmax=5)
fig.savefig("sources.svg")

# Save the results.
pd.DataFrame(ways, columns=["way", "genes", "chrY", "chrX", "low"]).to_csv("ways.csv", index=False)
pd.DataFrame({"probe": expression.index[on_y], "ttest": plain[on_y, 1], "month": adjusted[on_y, 1], "combat": combed[on_y, 1], "sva": found[on_y, 1]}).to_csv("chrY.csv", index=False)
table = pd.DataFrame({"sample": expression.columns.str.removesuffix(".CEL.gz"), "date": info.date.dt.strftime("%Y-%m-%d").to_numpy(), "sex": np.where(sex == 1, "F", "M"), "PC1": v[0]})
for i in range(count):
    table[f"SV{i + 1}"] = hidden[:, i]
table.to_csv("samples.csv", index=False)
print("saved ways.csv chrY.csv samples.csv")
