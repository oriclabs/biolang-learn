# Trimming and filtering with Trimmomatic, then FastQC, read with pandas: the course's own
# tools on the reads of the three clones, the trimmed reads' quality drawn with matplotlib.
import glob
import os
import re
import shutil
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
        elif name and not line.startswith("##"):
            rows.append(line.lstrip("#").split("\t"))
    return found


# Look at the Nextera adapters.
# Trimmomatic comes with files of adapter sequences; the course copies the Nextera ones
# next to the reads, where this lesson's download puts them too.
lines = open("data/NexteraPE-PE.fa", encoding="utf-8").read().split()
for name, seq in zip(lines[0::2], lines[1::2]):
    print(f"{name[1:]} {len(seq)} {seq}")


# Trim one pair of files.
# As the course runs it, from the folder of the reads. Trimmomatic writes its report to
# stderr; its last lines give the counts.
def trim(base):
    ran = subprocess.run([os.environ.get("TRIMMOMATIC", "trimmomatic"), "PE",
                          f"{base}_1.fastq.gz", f"{base}_2.fastq.gz",
                          f"{base}_1.trim.fastq.gz", f"{base}_1un.trim.fastq.gz",
                          f"{base}_2.trim.fastq.gz", f"{base}_2un.trim.fastq.gz",
                          "SLIDINGWINDOW:4:20", "MINLEN:25", "ILLUMINACLIP:NexteraPE-PE.fa:2:40:15"],
                         cwd="data", capture_output=True, text=True, check=True)
    return next(line for line in ran.stderr.splitlines() if line.startswith("Input Read Pairs:"))


print(trim("SRR2589044"))

# Look at the output files.
for f in sorted(glob.glob("data/SRR2589044*")):
    print(f"{os.path.basename(f)} {os.path.getsize(f) / 1048576:.1f}M")

# Trim every pair with a loop.
counts = []
for infile in sorted(glob.glob("data/*_1.fastq.gz")):
    base = os.path.basename(infile).removesuffix("_1.fastq.gz")
    line = trim(base)
    print(f"{base} {line}")
    n = [int(x) for x in re.findall(r": (\d+)", line)]
    counts.append({"sample": base, "input_pairs": n[0], "both_surviving": n[1], "forward_only": n[2],
                   "reverse_only": n[3], "dropped": n[4]})

# Move the trimmed files.
os.makedirs("data/trimmed_fastq")
for f in glob.glob("data/*.trim*"):
    shutil.move(f, "data/trimmed_fastq")
for n in sorted(os.listdir("data/trimmed_fastq")):
    print(n)

# Check the trimmed reads with FastQC.
# The course's bonus exercise: FastQC run again, on every trimmed file, its reports beside
# them. --svg keeps its pictures as SVG too.
out = "data/trimmed_fastq"
files = sorted(glob.glob(f"{out}/*.fastq.gz"))
subprocess.run([os.environ.get("FASTQC", "fastqc"), "--svg", "--quiet", *files],
               check=True, stdout=subprocess.DEVNULL)
for z in sorted(glob.glob(f"{out}/*.zip")):
    zipfile.ZipFile(z).extractall(out)
names = [os.path.basename(f).removesuffix(".fastq.gz") for f in files]
reports = {n: modules(f"{out}/{n}_fastqc/fastqc_data.txt") for n in names}
basics = {n: dict(r["Basic Statistics"][1].values) for n, r in reports.items()}

for b in basics.values():
    print(f"{b['Filename']} reads {b['Total Sequences']} length {b['Sequence length']} GC {b['%GC']}%")

# The quality at each position, drawn as FastQC draws it: bands of bad, reasonable and good
# quality, a box from the lower to the upper quartile, whiskers to the 10th and 90th
# percentiles, the median in red and the mean as a blue line.
per_base = []
for n, r in reports.items():
    q = r["Per base sequence quality"][1].rename(columns={
        "Base": "base", "Mean": "mean", "Median": "median", "Lower Quartile": "lower_quartile",
        "Upper Quartile": "upper_quartile", "10th Percentile": "p10", "90th Percentile": "p90"})
    q[q.columns[1:]] = q[q.columns[1:]].astype(float)
    q.insert(0, "file", n + ".fastq.gz")
    q.insert(1, "position", n + " " + q.base)
    per_base.append(q)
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
    ax.set_title(f"Quality scores across all bases ({basics[n]['Encoding']} encoding)")
    fig.tight_layout()
    fig.savefig(f"per_base_quality_{n}.svg")
    plt.close(fig)
per_base = pd.concat(per_base, ignore_index=True)
for f, q in per_base.groupby("file", sort=False):
    worst = q.loc[q.lower_quartile.idxmin()]
    print(f"{f} lowest median {q['median'].min():.1f}, lowest lower quartile {worst.lower_quartile:.1f} at {worst.base}")

statuses = pd.concat([pd.read_csv(f"{out}/{n}_fastqc/summary.txt", sep="\t", names=["status", "module", "file"])
                      for n in names], ignore_index=True)
statuses["file"] = statuses.file.str.removesuffix(".fastq.gz")
for s in ["PASS", "WARN", "FAIL"]:
    print(f"{s} {(statuses.status == s).sum()}")
for r in statuses[statuses.module == "Adapter Content"].itertuples():
    print(f"{r.file} adapter content {r.status}")

# Save the results.
pd.DataFrame(counts).to_csv("trimming.csv", index=False)
pd.DataFrame([{"file": b["Filename"], "reads": int(b["Total Sequences"]), "length": b["Sequence length"],
               "gc": int(b["%GC"])} for b in basics.values()]).to_csv("statistics.csv", index=False)
per_base[["position", "mean", "median", "lower_quartile", "upper_quartile", "p10", "p90"]].to_csv(
    "per_base_quality.csv", index=False)
(statuses.pivot(index="module", columns="file", values="status").loc[statuses.module.unique()]
 .reset_index().to_csv("summaries.csv", index=False))
