"""The lesson in pandas and Matplotlib, written by us. STAR, samtools and Qualimap run in their
containers, so Docker or Podman must be running. Run from the lesson's folder, with data/ beside it."""
import os
import subprocess
import zipfile

import matplotlib.pyplot as plt
import pandas as pd

# Unpack the reads and the genome.
zipfile.ZipFile("data/unix_lesson.zip").extractall("data")
folder = "data/unix_lesson"
samples = ["Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3"]
runtime = os.environ.get("CONTAINER", "docker")
def tool(image, command):
    subprocess.run([runtime, "run", "--rm", "-v", f"{os.getcwd()}:/work", "-w", "/work", f"quay.io/biocontainers/{image}", *command.split()], check=True, capture_output=True)
STAR = "star:2.7.11b--h5ca1c30_8"

# Build the genome index.
os.makedirs("results/STAR")
gtf = f"{folder}/reference_data/chr1-hg19_genes.gtf"
tool(STAR, f"STAR --runMode genomeGenerate --runThreadN 4 --genomeDir results/index --outTmpDir /tmp/star --genomeFastaFiles {folder}/reference_data/chr1.fa --sjdbGTFfile {gtf} --sjdbOverhang 99 --genomeSAindexNbases 12 --genomeSAsparseD 4 --limitGenomeGenerateRAM 3000000000 --outFileNamePrefix results/index_")

# Align the reads of every sample.
for s in samples:
    tool(STAR, f"STAR --runThreadN 4 --genomeDir results/index --outTmpDir /tmp/star --readFilesIn {folder}/raw_fastq/{s}.subset.fq --outFileNamePrefix results/STAR/{s}_ --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes Standard --limitBAMsortRAM 1000000000")

# See how many reads found a place.
rows = []
for s in samples:
    log = dict(map(str.strip, line.split("|")) for line in open(f"results/STAR/{s}_Log.final.out") if "|" in line)
    def value(name):
        return float(log[name].rstrip("%"))
    rows.append({"sample": s, "reads": int(value("Number of input reads")), "unique": value("Uniquely mapped reads %"), "several": value("% of reads mapped to multiple loci"), "too_short": value("% of reads unmapped: too short"), "splices": int(value("Number of splices: Total")), "known": int(value("Number of splices: Annotated (sjdb)"))})
mapping = pd.DataFrame(rows)
for r in rows:
    print(f"{r['sample']}: {r['unique']:.2f}% in one place, {r['several']:.2f}% in several, {r['too_short']:.2f}% nowhere")

# Look at a read that spans an intron.
def bam(s):
    return f"results/STAR/{s}_Aligned.sortedByCoord.out.bam"
tool("samtools:1.24--h9dcdb79_1", f"samtools view -o results/Mov10_oe_1.sam {bam('Mov10_oe_1')}")
alignments = [line.split("\t") for line in open("results/Mov10_oe_1.sam")]
spliced = [a for a in alignments if "N" in a[5]]
one = spliced[0]
print(f"{one[0]} starts at {one[2]}:{one[3]}, {one[5]}")
print(f"{len(spliced)} of {len(alignments)} lines have an intron in them")

# Run Qualimap on two samples.
for s in ["Irrel_kd_1", "Mov10_oe_1"]:
    tool("qualimap:2.2.2c--hdfd78af_2", f"qualimap rnaseq -outdir results/qualimap/{s} -a proportional -bam {bam(s)} -p strand-specific-reverse -gtf {gtf} --java-mem-size=2500M")

# See where the reads fall.
zipfile.ZipFile("data/full_qualimap.zip").extractall("data")
paths = {"Irrel_kd_1": "results/qualimap/Irrel_kd_1", "Mov10_oe_1": "results/qualimap/Mov10_oe_1", "Mov10_oe_1, all reads": "data/Mov10_oe_1_fulldata_qualimap"}
reports = {s: dict(map(str.strip, line.split(" = ")) for line in open(f"{path}/rnaseq_qc_results.txt") if " = " in line) for s, path in paths.items()}
rows = []
for s, report in reports.items():
    for place in ["exonic", "intronic", "intergenic"]:
        count, percent = report[place].split(" (")
        rows.append({"id": f"{s}, {place}", "sample": s, "place": place, "alignments": int(count.replace(",", "")), "percent": float(percent.rstrip("%)"))})
origin = pd.DataFrame(rows)
for r in rows:
    print(f"{r['id']}: {r['percent']:.2f}%")
def points(data, x, y, title, xlabel, ylabel, file):
    fig, ax = plt.subplots(figsize=(8, 5))
    for s, part in data.groupby("sample"):
        ax.scatter(part[x], part[y], label=s, s=12)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.legend()
    plt.savefig(file)
points(origin, "place", "percent", "Where the reads fall", "Place", "Percent of alignments", "origin.svg")

# Follow the coverage along the genes.
parts = []
for s, path in paths.items():
    rows = pd.read_table(f"{path}/raw_data_qualimapReport/coverage_profile_along_genes_(total).txt", comment="#", names=["position", "depth"])
    position = rows.position.astype(int)
    parts.append(pd.DataFrame({"id": s + ", " + position.astype(str), "sample": s, "position": position, "coverage": (rows.depth / rows.depth.mean()).round(4)}))
coverage = pd.concat(parts)
points(coverage, "position", "coverage", "Coverage along the genes", "Position in the gene, % from the 5' end", "Coverage (1 = average)", "coverage.svg")
bias = pd.DataFrame([{"sample": s, "five_prime": float(r["5' bias"]), "three_prime": float(r["3' bias"]), "ratio": float(r["5'-3' bias"])} for s, r in reports.items()])
for r in bias.itertuples():
    print(f"{r.sample}: 5' {r.five_prime:.2f}, 3' {r.three_prime:.2f}, ratio {r.ratio:.2f}")

mapping.to_csv("mapping.csv", index=False)
origin.to_csv("origin.csv", index=False)
coverage.to_csv("coverage.csv", index=False)
bias.to_csv("bias.csv", index=False)
