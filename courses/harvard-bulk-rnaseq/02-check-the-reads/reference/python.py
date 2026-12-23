"""The lesson in pandas and Matplotlib, written by us. FastQC runs in its container, so Docker or
Podman must be running. Run from the lesson's folder, with data/ beside it."""
import os
import re
import subprocess
import zipfile

import matplotlib.pyplot as plt
import pandas as pd

# Unpack the reads.
zipfile.ZipFile("data/unix_lesson.zip").extractall("data")
folder = "data/unix_lesson"
samples = ["Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3"]
def reads_of(sample):
    return f"{folder}/raw_fastq/{sample}.subset.fq"

# Look at one read.
with open(reads_of("Mov10_oe_1")) as f:
    read = [next(f).rstrip() for _ in range(4)]
print(read[0], read[1], read[3], sep="\n")
scores = [ord(c) - 33 for c in read[3]]
print(f"{len(scores)} bases, scores {min(scores)} to {max(scores)}")

# Run FastQC on every sample.
FASTQC = "quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
os.makedirs("results/fastqc")
runtime = os.environ.get("CONTAINER", "docker")
subprocess.run([runtime, "run", "--rm", "-v", f"{os.getcwd()}:/work", "-w", "/work", FASTQC, "fastqc", "-t", "3", "--extract", "--delete", "-o", "results/fastqc", *map(reads_of, samples)], check=True, capture_output=True)
def report(sample, file):
    return [line.split("\t") for line in open(f"results/fastqc/{sample}.subset_fastqc/{file}").read().strip().split("\n")]
reports = {s: report(s, "fastqc_data.txt") for s in samples}
# The rows of one module, without its title and the names of its columns.
def module(lines, title):
    start = [line[0] for line in lines].index(f">>{title}")
    end = next(i for i in range(start, len(lines)) if lines[i][0] == ">>END_MODULE")
    return [line for line in lines[start + 1:end] if not line[0].startswith("#")]
rows = []
for s, lines in reports.items():
    basic = dict(module(lines, "Basic Statistics"))
    unique_part = float(next(line[1] for line in lines if line[0] == "#Total Deduplicated Percentage"))
    rows.append({"sample": s, "reads": int(basic["Total Sequences"]), "length": int(basic["Sequence length"]), "gc": int(basic["%GC"]), "duplicates": round(100 - unique_part, 1)})
statistics = pd.DataFrame(rows)
for r in statistics.itertuples():
    print(f"{r.sample}: {r.reads} reads of {r.length} bases, GC {r.gc}%, {r.duplicates:.1f}% duplicates")

# Put the verdicts side by side.
summary = pd.DataFrame({s: {line[1]: line[0] for line in report(s, "summary.txt")} for s in samples}).rename_axis("module")
for name, row in summary.iterrows():
    print(f"{name}: {' '.join(row)}")

# Follow the quality along the read.
def middle(label):
    ends = [int(v) for v in label.split("-")]
    return sum(ends) / len(ends)
quality = pd.DataFrame([{"place": f"{s} {q[0]}", "sample": s, "position": middle(q[0]), "mean": round(float(q[1]), 3), "lower_quartile": float(q[3])} for s, lines in reports.items() for q in module(lines, "Per base sequence quality")])
def curves(t, x, y, by, title, xlabel, ylabel, file):
    fig, ax = plt.subplots(figsize=(8, 5))
    for name, rows in t.groupby(by):
        ax.plot(rows[x], rows[y], ".-", label=name)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5))
    fig.savefig(file, bbox_inches="tight")
curves(quality, "position", "mean", "sample", "Quality along the read", "Position in the read", "Mean quality", "quality.svg")
for s, rows in quality.groupby("sample"):
    worst = rows.loc[rows["lower_quartile"].idxmin()]
    print(f"{s}: lowest lower quartile {worst['lower_quartile']:.0f} at position {worst['position']:.0f}")

# See the first bases, which are never random.
content = pd.DataFrame([{"place": f"{c[0]} {base}", "position": middle(c[0]), "base": base, "percent": round(float(c[i + 1]), 3)} for c in module(reports["Mov10_oe_1"], "Per base sequence content") for i, base in enumerate("GATC")])
curves(content, "position", "percent", "base", "Bases along the read, Mov10_oe_1", "Position in the read", "Percent of reads", "bases.svg")
spread = content.groupby("position")["percent"].agg(lambda p: p.max() - p.min())
print(f"most and least common base differ by up to {spread[spread.index <= 12].max():.1f} points in the first 12 positions, {spread[(spread.index > 12) & (spread.index < 95)].max():.1f} later")

# Compare the GC of the reads.
gc = pd.DataFrame([{"place": f"{s} {g[0]}", "sample": s, "gc": int(g[0]), "count": float(g[1])} for s, lines in reports.items() for g in module(lines, "Per sequence GC content")])
gc["percent"] = (gc["count"] / gc.groupby("sample")["count"].transform("sum") * 100).round(3)
curves(gc, "gc", "percent", "sample", "GC content of the reads", "GC of a read, %", "Percent of reads", "gc.svg")
for s, rows in gc.groupby("sample"):
    peak = rows.loc[rows["percent"].idxmax()]
    print(f"{s}: highest at GC {peak['gc']}%, {peak['percent']:.1f}% of the reads")

# Ask where the repeated sequences come from.
# MOV10 as it leaves the cell: its exons, cut from chromosome 1 and joined.
gtf = [line.split("\t") for line in open(f"{folder}/reference_data/chr1-hg19_genes.gtf") if 'transcript_id "NM_001130079"' in line]
exons = sorted((int(g[3]), int(g[4])) for g in gtf if g[2] == "exon")
chr1 = re.sub(r">.*|\s", "", open(f"{folder}/reference_data/chr1.fa").read())
mov10 = "".join(chr1[a - 1:b] for a, b in exons).upper()
print(f"MOV10: {len(exons)} exons, {len(mov10)} bases")
mouse = "".join(open("data/mouse_mov10.fa").read().split("\n")[1:])
print(f"mouse Mov10: {len(mouse)} bases")
# The kit keeps the strand, and these reads run against the gene: turn each around first.
rows = []
for s, lines in reports.items():
    found = [(f[0].translate(str.maketrans("ACGT", "TGCA"))[::-1], float(f[2])) for f in module(lines, "Overrepresented sequences")]
    from_mouse = [percent for seq, percent in found if seq in mouse]
    rows.append({"sample": s, "sequences": len(found), "human": sum(seq in mov10 for seq, _ in found), "mouse": len(from_mouse), "percent": round(sum(from_mouse), 2)})
repeated = pd.DataFrame(rows)
for r in repeated.itertuples():
    print(f"{r.sample}: {r.sequences} sequences, {r.human} in human MOV10, {r.mouse} in mouse Mov10 ({r.percent:.2f}% of the reads)")

statistics.to_csv("statistics.csv", index=False)
summary.to_csv("verdicts.csv")
quality.to_csv("quality.csv", index=False)
content.to_csv("bases.csv", index=False)
gc[["place", "sample", "gc", "percent"]].to_csv("gc.csv", index=False)
repeated.to_csv("repeated.csv", index=False)
