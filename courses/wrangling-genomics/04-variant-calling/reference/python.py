# Variant calling without BioLang: the course's tools, bwa, samtools and bcftools, run in their
# BioContainers images from Python, the BAM file read with gzip and struct as the SAM/BAM
# specification lays it out, the VCF files with pandas, and IGV's view drawn with matplotlib.
import gzip
import os
import shutil
import struct
import subprocess
import tarfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from matplotlib.patches import Polygon

plt.rcParams["svg.fonttype"] = "none"


def read_bam(path):
    """Each record of a BAM file as (flag, pos, cigar, seq): pos 1-based, cigar as (length, op)."""
    with gzip.open(path, "rb") as f:
        data = f.read()
    assert data[:4] == b"BAM\1"
    at = 8 + struct.unpack_from("<i", data, 4)[0]
    for _ in range(struct.unpack_from("<i", data, at)[0]):
        at += 4
        name_length = struct.unpack_from("<i", data, at)[0]
        at += 4 + name_length + 4
    records = []
    while at < len(data):
        size, ref, pos, name_length, _, _, n_cigar, flag, n_seq = struct.unpack_from("<iiiBBHHHi", data, at)
        body = at + 36 + name_length
        cigar = [(c >> 4, "MIDNSHP=X"[c & 15]) for c in struct.unpack_from(f"<{n_cigar}I", data, body)]
        packed = data[body + 4 * n_cigar: body + 4 * n_cigar + (n_seq + 1) // 2]
        seq = "".join("=ACMGRSVTWYHKDBN"[b >> 4] + "=ACMGRSVTWYHKDBN"[b & 15] for b in packed)[:n_seq]
        records.append((flag, pos + 1, cigar, seq))
        at += 4 + size
    return records


def read_vcf(path):
    """The variants of a VCF file as a table, INFO as a dict a row."""
    rows = [line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#")]
    v = pd.DataFrame([r[:8] for r in rows], columns=["chrom", "pos", "id", "ref", "alt", "qual", "filter", "info"])
    v["pos"] = v["pos"].astype(int)
    v["qual"] = v["qual"].astype(float)
    v["info"] = v["info"].map(lambda s: dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in s.split(";")))
    return v


# Download the reference genome.
# The download is the gzipped FASTA from NCBI; the course unpacks it into data/ref_genome.
os.makedirs("data/ref_genome", exist_ok=True)
with gzip.open("data/ecoli_rel606.fasta.gz", "rb") as f, open("data/ref_genome/ecoli_rel606.fasta", "wb") as out:
    shutil.copyfileobj(f, out)
genome = next(SeqIO.parse("data/ref_genome/ecoli_rel606.fasta", "fasta"))
print(f"{genome.description} {len(genome.seq)} bases")

# Unpack the small trimmed reads.
# A subset of the trimmed reads of the last lesson, 175,000 pairs a sample, from the course's
# figshare archive.
with tarfile.open("data/sub.tar.gz") as tar:
    tar.extractall("data", filter="data")
os.rename("data/sub", "data/trimmed_fastq_small")
for name in sorted(os.listdir("data/trimmed_fastq_small")):
    print(f"{name} {round(os.path.getsize(f'data/trimmed_fastq_small/{name}') / 1048576, 1)}M")

# Make the results folders.
for d in ["sam", "bam", "bcf", "vcf"]:
    os.makedirs(f"results/{d}", exist_ok=True)

# Find the tools.
# Each tool runs in its BioContainers image, at the versions the course's output shows.
runtime = next((r for r in ["docker", "podman"] if shutil.which(r) and subprocess.run([r, "version"], capture_output=True).returncode == 0), None)
if runtime is None:
    raise SystemExit("No container runtime found: install Docker or Podman, and start it.")
pinned = {"bwa": "0.7.17--he4a0461_11", "samtools": "1.9--h10a08f8_12", "bcftools": "1.8--h4da6232_3", "perl": "5.32"}
image = {name: f"quay.io/biocontainers/{name}:{version}" for name, version in pinned.items()}
for i in image.values():
    subprocess.run([runtime, "pull", "-q", i], capture_output=True, check=True)
# The folder is mounted at /data in the container, as BioLang does.
def run(tool, command, env=()):
    flags = [x for pair in env for x in ("-e", pair)]
    r = subprocess.run([runtime, "run", "--rm", "-v", f"{os.path.abspath('.')}:/data", "-w", "/data", *flags, image[tool], "sh", "-c", command],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"{tool} failed: {r.stderr}")
    return r
print(f"runtime: {runtime}")
for name in ["bwa", "samtools", "bcftools", "perl"]:
    print(image[name])

# Index the reference genome.
indexed = run("bwa", "bwa index data/ref_genome/ecoli_rel606.fasta")
print("\n".join(l for l in indexed.stderr.splitlines() if l.startswith("[main]") and not l.startswith("[main] Real time")))
print("\n".join(sorted(n for n in os.listdir("data/ref_genome") if n.startswith("ecoli_rel606.fasta."))))

# Align the reads to the reference genome.
aligned = run("bwa", "bwa mem data/ref_genome/ecoli_rel606.fasta data/trimmed_fastq_small/SRR2584866_1.trim.sub.fastq data/trimmed_fastq_small/SRR2584866_2.trim.sub.fastq > results/sam/SRR2584866.aligned.sam")
said = aligned.stderr.splitlines()
print(next(l for l in said if "candidate unique pairs" in l))
print(next(l for l in said if l.startswith("[main] Version")))
print(f"SAM records: {sum(1 for l in open('results/sam/SRR2584866.aligned.sam') if not l.startswith('@'))}")

# Convert the SAM file to BAM.
run("samtools", "samtools view -S -b results/sam/SRR2584866.aligned.sam > results/bam/SRR2584866.aligned.bam")
print(f"SAM {os.path.getsize('results/sam/SRR2584866.aligned.sam') / 1048576:.1f}M, BAM {os.path.getsize('results/bam/SRR2584866.aligned.bam') / 1048576:.1f}M")

# Sort the BAM file by coordinates.
run("samtools", "samtools sort -o results/bam/SRR2584866.aligned.sorted.bam results/bam/SRR2584866.aligned.bam")
bam = "results/bam/SRR2584866.aligned.sorted.bam"
reads = read_bam(bam)
placed = [pos for flag, pos, _, _ in reads if not flag & 4]
print(f"first five positions {' '.join(map(str, placed[:5]))}; last {placed[-1]}")
print(f"{len(reads) - len(placed)} unmapped reads at the end")

# Count the alignments with flagstat.
# samtools' counts, then the same counts from the flags of the BAM file's records.
flags = run("samtools", f"samtools flagstat {bam}").stdout
print(flags, end="")
count = lambda what: int(next(l for l in flags.splitlines() if what in l).split(" ")[0])
f = np.array([r[0] for r in reads])
has = lambda bit: (f & bit) != 0
paired = ~has(256) & ~has(2048) & has(1)
flagstats = pd.DataFrame({
    "measure": ["in total", "secondary", "supplementary", "duplicates", "mapped", "paired in sequencing", "read1", "read2", "properly paired"],
    "samtools": [count(w) for w in [" in total", " secondary", " supplementary", " duplicates", " mapped (", " paired in sequencing", " read1", " read2", " properly paired"]],
    "read": [len(f), has(256).sum(), has(2048).sum(), has(1024).sum(), (~has(4)).sum(), paired.sum(), (paired & has(64)).sum(),
             (paired & has(128)).sum(), (paired & has(2) & ~has(4)).sum()]})
print(f"flagstat the same: {str((flagstats['samtools'] == flagstats['read']).all()).lower()}")

# Calculate the read coverage of positions in the genome.
run("bcftools", f"bcftools mpileup -O b -o results/bcf/SRR2584866_raw.bcf -f data/ref_genome/ecoli_rel606.fasta {bam}")
print(f"raw BCF {os.path.getsize('results/bcf/SRR2584866_raw.bcf') / 1048576:.1f}M")
# The bases each read lines up with the genome; deletions and skips add nothing, as in samtools.
size = len(genome.seq)
steps = np.zeros(size + 2, dtype=np.int64)
counted = [r for r in reads if not r[0] & (4 | 256 | 512 | 1024)]
for flag, pos, cigar, _ in counted:
    at = pos
    for n, op in cigar:
        if op in "M=X":
            steps[at] += 1
            steps[at + n] -= 1
        if op in "MDN=X":
            at += n
depth = np.cumsum(steps)[1:size + 1]
covered = int((depth > 0).sum())
print(f"mean depth {depth.mean():.2f}, {covered} of {size} positions covered ({covered / size * 100:.2f}%)")

# Detect the single nucleotide variants.
run("bcftools", "bcftools call --ploidy 1 -m -v -o results/vcf/SRR2584866_variants.vcf results/bcf/SRR2584866_raw.bcf")
called = read_vcf("results/vcf/SRR2584866_variants.vcf")
indel = called["info"].map(lambda i: "INDEL" in i)
print(f"variants called {len(called)}: {(~indel).sum()} SNPs, {indel.sum()} indels")

# Filter and report the SNV variants in variant calling format.
# vcfutils.pl comes with bcftools and is a Perl script; the bcftools image has no Perl, so the
# script is copied out of it and run in the Perl image.
run("bcftools", "cp /usr/local/bin/vcfutils.pl results/vcfutils.pl")
run("perl", "perl results/vcfutils.pl varFilter results/vcf/SRR2584866_variants.vcf > results/vcf/SRR2584866_final_variants.vcf")
final = read_vcf("results/vcf/SRR2584866_final_variants.vcf")
print(f"variants after filtering {len(final)}")

# Of varFilter's rules, the one these calls fail is its minimum of 2 reads with the other
# base, from DP4's last two numbers (alternate reads on the forward and reverse strands).
dp4 = called["info"].map(lambda i: [int(x) for x in i["DP4"].split(",")])
called["alt_reads"] = dp4.map(lambda d: d[2] + d[3])
kept = called[called["alt_reads"] >= 2]
dropped = called[called["alt_reads"] < 2]
print(f"at least 2 alternate reads: {len(kept)}; the same as varFilter's: {str(list(kept['pos']) == list(final['pos'])).lower()}")
for _, v in dropped.iterrows():
    print(f"dropped {v['pos']} {v['ref']}>{v['alt']} QUAL {v['qual']:g} DP {v['info']['DP']} DP4 {v['info']['DP4']}")

# Compare transitions and transversions.
def tstv(path):
    line = next(l for l in run("bcftools", f"bcftools stats {path}").stdout.splitlines() if l.startswith("TSTV\t")).split("\t")
    return int(line[2]), int(line[3]), float(line[4])
rows = []
for name, v in [("SRR2584866_variants.vcf", called), ("SRR2584866_final_variants.vcf", final)]:
    tool = tstv(f"results/vcf/{name}")
    snps = v[(v["ref"].str.len() == 1) & (v["alt"].str.len() == 1)]
    ts = int((snps["ref"] + snps["alt"]).isin(["AG", "GA", "CT", "TC"]).sum())
    tv = len(snps) - ts
    print(f"{name}: bcftools ts {tool[0]} tv {tool[1]} ts/tv {tool[2]:g}; Python ts {ts} tv {tv} ts/tv {ts / tv:.2f}")
    rows.append({"file": name, "ts": ts, "tv": tv, "ratio": round(ts / tv, 2), "bcftools_ratio": tool[2]})
ts_tv = pd.DataFrame(rows)

# Explore the VCF format.
header = [l.rstrip("\n") for l in open("results/vcf/SRR2584866_final_variants.vcf") if l.startswith("##")]
print("\n".join(l for l in header if l.startswith(("##fileformat", "##contig", "##bcftoolsVersion"))))
print(f"{len(header)} header lines")
table = pd.DataFrame({"pos": final["pos"], "chrom": final["chrom"], "ref": final["ref"], "alt": final["alt"], "qual": final["qual"],
                      "dp": final["info"].map(lambda i: int(i["DP"])), "mq": final["info"].map(lambda i: int(i["MQ"]))})
print(table.head(12).to_string(index=False))

# Index the BAM file.
run("samtools", f"samtools index {bam}")
print(f"index {os.path.basename(bam)}.bai {os.path.getsize(bam + '.bai')} bytes")

# View the alignment with tview.
# tview is interactive; -d T prints one screen as text instead, from the position given.
view = run("samtools", f"samtools tview -d T -p CP000819.1:4377235 {bam} data/ref_genome/ecoli_rel606.fasta", env=["COLUMNS=130"])
print("\n".join(view.stdout.split("\n")[:12]))

# The bases the reads hold at 4377265, the course's exercise, and the genome's base there.
bases = {b: 0 for b in "ACGTN"}
for flag, pos, cigar, seq in counted:
    at, q = pos, 0
    for n, op in cigar:
        if op in "M=X" and at <= 4377265 < at + n:
            b = seq[q + 4377265 - at]
            bases[b if b in bases else "N"] += 1
        at += n if op in "MDN=X" else 0
        q += n if op in "MIS=X" else 0
print(f"4377265: reference {genome.seq[4377264]}, reads A {bases['A']} C {bases['C']} G {bases['G']} T {bases['T']}")

# Draw the alignment as IGV shows it.
# IGV is a desktop program; this draws its view of the variant at 4377265 from the same files:
# the depth at each position, the reads as arrows along their strand, and the filtered variants.
left, right = 4377215, 4377315
coverage = pd.DataFrame({"pos": range(left, right + 1), "depth": depth[left - 1:right]})
shown = []
for flag, pos, cigar, _ in reads:
    end = pos - 1 + sum(n for n, op in cigar if op in "MDN=X")
    if not flag & (4 | 256) and pos <= right and end >= left:
        shown.append((pos, end, "-" if flag & 16 else "+"))
marks = final[(final["pos"] >= left) & (final["pos"] <= right)]
span = right - left
fig = plt.figure(figsize=(7, 7))
axis_ax = fig.add_axes([0.09, 0.91, 0.89, 0.07])
mark_ax = fig.add_axes([0.09, 0.86, 0.89, 0.04])
cover_ax = fig.add_axes([0.09, 0.66, 0.89, 0.19])
read_ax = fig.add_axes([0.09, 0.01, 0.89, 0.64])
for ax in (axis_ax, mark_ax, cover_ax, read_ax):
    ax.set_xlim(left, right)
axis_ax.axhline(0, color="darkgrey", linewidth=1.5)
step = min((m * 10 ** e for e in range(9) for m in (1, 2, 5)), key=lambda s: abs(span / s - 10))
for i, tick in enumerate(np.arange(np.ceil(left / step) * step, right, step)):
    up = 1 if i % 2 == 0 else -1
    axis_ax.plot([tick, tick], [0, 0.35 * up], color="darkgrey", linewidth=1.5)
    axis_ax.text(tick, 0.5 * up, f"{tick / 1e6:g} mb", ha="center", va="bottom" if up > 0 else "top", color="grey", fontsize=7)
axis_ax.set_ylim(-1.2, 1.2)
axis_ax.axis("off")
for _, v in marks.iterrows():
    mark_ax.add_patch(plt.Rectangle((v["pos"] - 0.5, -0.25), 1, 0.5, facecolor="darkblue", edgecolor="darkgrey", linewidth=0.75))
    mark_ax.text(v["pos"] - 1, 0, f"{v['ref']}>{v['alt']}", ha="right", va="center", color="grey", fontsize=7, fontweight="bold")
mark_ax.set_ylim(-0.6, 0.6)
mark_ax.set_xticks([]); mark_ax.set_yticks([])
mark_ax.set_ylabel("variants", fontsize=7)
cover_ax.vlines(coverage["pos"], coverage["depth"].min(), coverage["depth"], color="grey", linewidth=0.75)
cover_ax.set_ylim(coverage["depth"].min(), coverage["depth"].max() * 1.03)
cover_ax.set_xticks([])
cover_ax.set_ylabel("coverage")
read_ax.set_xticks([]); read_ax.set_yticks([])
# Rows as IRanges' disjointBins gives them, which Gviz uses: by start, each read in the first
# row whose last read ends before it starts.
rows = []
for start, end, strand in sorted(shown):
    row = next((r for r, last in enumerate(rows) if last < start), len(rows))
    rows[row:row + 1] = [end]
    y = -row
    head = min(0.4 * (end - start), 0.045 * span)
    if strand == "+":
        shape = [(start, y - 0.25), (end - head, y - 0.25), (end - head, y - 0.37), (end, y), (end - head, y + 0.37), (end - head, y + 0.25), (start, y + 0.25)]
    else:
        shape = [(end, y - 0.25), (start + head, y - 0.25), (start + head, y - 0.37), (start, y), (start + head, y + 0.37), (start + head, y + 0.25), (end, y + 0.25)]
    read_ax.add_patch(Polygon(shape, closed=True, facecolor="#BEBEBE", edgecolor="darkgrey", linewidth=0.75))
read_ax.set_ylim(-len(rows) + 0.4, 0.6)
read_ax.set_ylabel("reads")
fig.savefig("igv.svg", format="svg")
plt.close(fig)
print(f"{len(shown)} reads drawn, {len(marks)} variant")

# Save the results.
flagstats.to_csv("flagstat.csv", index=False)
ts_tv.to_csv("tstv.csv", index=False)
table.to_csv("variants.csv", index=False)
pd.DataFrame({"pos": dropped["pos"], "chrom": dropped["chrom"], "ref": dropped["ref"], "alt": dropped["alt"], "qual": dropped["qual"],
              "dp": dropped["info"].map(lambda i: int(i["DP"])), "alt_reads": dropped["alt_reads"]}).to_csv("filtered_out.csv", index=False)
coverage.to_csv("coverage.csv", index=False)
print("saved flagstat.csv, tstv.csv, variants.csv, filtered_out.csv, coverage.csv and igv.svg")
