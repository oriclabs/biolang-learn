# Quality control with FastQC and pandas: the course's own tool on the reads of the three
# clones, its reports read back and the quality at each position drawn with matplotlib.
import glob
import gzip
import os
import subprocess
import zipfile

import matplotlib

matplotlib.use("svg")
import matplotlib.pyplot as plt
import pandas as pd


def modules(path):
    """The modules of a fastqc_data.txt: name -> (status, table)."""
    found, name, rows = {}, None, []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\r\n")
        if line.startswith(">>END_MODULE"):
            # A module that found nothing, such as no overrepresented sequences, has no rows.
            found[name] = (status, pd.DataFrame(rows[1:], columns=rows[0]) if rows else pd.DataFrame())
        elif line.startswith(">>"):
            name, status = line[2:].split("\t")
            rows = []
        elif line.startswith("#Total Deduplicated Percentage"):
            found["deduplicated"] = float(line.split("\t")[1])
        elif name and not line.startswith("##"):
            rows.append(line.lstrip("#").split("\t"))
    return found


# Look at the first read.
with gzip.open("data/SRR2584863_1.fastq.gz", "rt") as f:
    first_read = [next(f).rstrip("\n") for _ in range(4)]

print("\n".join(first_read))

# Decode its quality scores.
# Each character is a score: its code minus 33 (Sanger and Illumina 1.8 onwards).
scores = [ord(c) - 33 for c in first_read[3]]
decoded = pd.DataFrame({"position": range(1, len(scores) + 1), "base": list(first_read[1]),
                        "symbol": list(first_read[3]), "score": scores, "error": [10 ** (-s / 10) for s in scores]})

print(f"scores {min(scores)} to {max(scores)}, mean {sum(scores) / len(scores):.1f}")
print(f"score 2 (#) at {scores.count(2)} bases, below 20 at {sum(s < 20 for s in scores)}")

# Run FastQC on every file.
# As the course does: fastqc *.fastq*, its reports moved to results/ and unzipped. --svg
# keeps its pictures as SVG too.
files = sorted(glob.glob("data/*.fastq.gz"))
out = "results/fastqc_untrimmed_reads"
os.makedirs(out)
subprocess.run([os.environ.get("FASTQC", "fastqc"), "--svg", "--quiet", "--outdir", out, *files],
               check=True, stdout=subprocess.DEVNULL)
for z in sorted(glob.glob(f"{out}/*.zip")):
    zipfile.ZipFile(z).extractall(out)

names = [os.path.basename(f).removesuffix(".fastq.gz") for f in files]
reports = {n: modules(f"{out}/{n}_fastqc/fastqc_data.txt") for n in names}

for n, r in reports.items():
    basic = dict(r["Basic Statistics"][1].values)
    print(f"{basic['Filename']} reads {basic['Total Sequences']} length {basic['Sequence length']} GC {basic['%GC']}% {basic['Encoding']}")

# Look at the quality at each position.
per_base = []
for n, r in reports.items():
    q = r["Per base sequence quality"][1].rename(columns={
        "Base": "base", "Mean": "mean", "Median": "median", "Lower Quartile": "lower_quartile",
        "Upper Quartile": "upper_quartile", "10th Percentile": "p10", "90th Percentile": "p90"})
    q[q.columns[1:]] = q[q.columns[1:]].astype(float)
    q.insert(0, "file", n + ".fastq.gz")
    q.insert(1, "position", n + " " + q.base)
    per_base.append(q)
    # Drawn as FastQC draws it: bands of bad, reasonable and good quality, a box from the
    # lower to the upper quartile, whiskers to the 10th and 90th percentiles, the median in
    # red and the mean as a blue line.
    fig, ax = plt.subplots(figsize=(8, 6))
    x = range(len(q))
    for low, high, colour in [(0, 20, "#e6afaf"), (20, 28, "#e6d7af"), (28, 100, "#afe6af")]:
        ax.axhspan(low, high, color=colour, zorder=0)
    ax.bar(x, q.upper_quartile - q.lower_quartile, bottom=q.lower_quartile, width=0.8,
           color="#f0f000", edgecolor="black", linewidth=0.5, zorder=2)
    ax.vlines(x, q.p10, q.lower_quartile, color="black", linewidth=0.5, zorder=1)
    ax.vlines(x, q.upper_quartile, q.p90, color="black", linewidth=0.5, zorder=1)
    ax.hlines(q["median"], [i - 0.4 for i in x], [i + 0.4 for i in x], color="#c80000", zorder=3)
    ax.plot(x, q["mean"], color="#0000c8", linewidth=1, zorder=4)
    ax.set_xticks(list(x), q.base, rotation=90, fontsize=7)
    ax.set_ylim(0, max(35, q.p90.max()))
    ax.set_xlim(-0.5, len(q) - 0.5)
    ax.set_xlabel("Position in read (bp)")
    ax.set_title(f"Quality scores across all bases ({dict(r['Basic Statistics'][1].values)['Encoding']} encoding)")
    fig.tight_layout()
    fig.savefig(f"per_base_quality_{n}.svg")
    plt.close(fig)

per_base = pd.concat(per_base, ignore_index=True)

for f, q in per_base.groupby("file", sort=False):
    worst = q.loc[q.lower_quartile.idxmin()]
    print(f"{f} lowest median {q['median'].min():.1f}, lowest lower quartile {worst.lower_quartile:.1f} at {worst.base}")

# Decode the other FastQC outputs.
one = reports["SRR2584863_1"]

print(f"deduplicated {one['deduplicated']:.2f}%, overrepresented {len(one['Overrepresented sequences'][1])}")

# Read the summary of one file.
print(open(f"{out}/SRR2584863_1_fastqc/summary.txt", encoding="utf-8").read(), end="")

# Put the summaries together.
summaries = "".join(open(f, encoding="utf-8").read() for f in sorted(glob.glob(f"{out}/*/summary.txt")))
os.makedirs("docs")
with open("docs/fastqc_summaries.txt", "w", encoding="utf-8") as f:
    f.write(summaries)

statuses = pd.concat([pd.read_csv(f"{out}/{n}_fastqc/summary.txt", sep="\t", names=["status", "module", "file"])
                      for n in names], ignore_index=True)
for s in ["PASS", "WARN", "FAIL"]:
    print(f"{s} {(statuses.status == s).sum()}")

# Save the results.
decoded.to_csv("first_read.csv", index=False)
pd.DataFrame([{"file": b["Filename"], "encoding": b["Encoding"], "reads": int(b["Total Sequences"]),
               "length": int(b["Sequence length"]), "gc": int(b["%GC"])}
              for b in (dict(r["Basic Statistics"][1].values) for r in reports.values())]).to_csv("statistics.csv", index=False)
per_base[["position", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90"]].to_csv(
    "per_base_quality.csv", index=False)
statuses["file"] = statuses.file.str.removesuffix(".fastq.gz")
(statuses.pivot(index="module", columns="file", values="status").loc[statuses.module.unique()]
 .reset_index().to_csv("summaries.csv", index=False))
