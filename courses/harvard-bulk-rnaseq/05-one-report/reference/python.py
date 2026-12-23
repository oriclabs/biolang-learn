"""The lesson in pandas and Matplotlib, written by us. The tools run in their containers, so Docker
or Podman must be running. Run from the lesson's folder, with data/ beside it."""
import os
import re
import subprocess
import zipfile

import matplotlib.pyplot as plt
import pandas as pd

# Unpack the reads and the genome.
zipfile.ZipFile("data/unix_lesson.zip").extractall("data")
ref, raw = "data/unix_lesson/reference_data/", "data/unix_lesson/raw_fastq/"
samples = ["Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3"]
runtime = os.environ.get("CONTAINER", "docker")
def tool(image, command):
    subprocess.run([runtime, "run", "--rm", "-v", f"{os.getcwd()}:/work", "-w", "/work", f"quay.io/biocontainers/{image}", *command.split()], check=True, capture_output=True)

# Run the four tools on every sample.
for folder in ["results/fastqc", "results/STAR", "results/salmon", "index"]:
    os.makedirs(folder)
tool("fastqc:0.12.1--hdfd78af_0", f"fastqc -t 3 -o results/fastqc {' '.join(raw + s + '.subset.fq' for s in samples)}")
STAR, SALMON = "star:2.7.11b--h5ca1c30_8", "salmon:1.10.3--h45fbf2d_5"
tool(STAR, f"STAR --runMode genomeGenerate --runThreadN 4 --genomeDir index/star --outTmpDir /tmp/star --genomeFastaFiles {ref}chr1.fa --sjdbGTFfile {ref}chr1-hg19_genes.gtf --sjdbOverhang 99 --genomeSAindexNbases 12 --genomeSAsparseD 4 --limitGenomeGenerateRAM 3000000000 --outFileNamePrefix index/star_")
tool("gffread:0.12.7--h077b44d_6", f"gffread -w index/transcripts.fa -g {ref}chr1.fa {ref}chr1-hg19_genes.gtf")
tool(SALMON, "salmon index -t index/transcripts.fa -i index/salmon -k 31")
for s in samples:
    fq = f"{raw}{s}.subset.fq"
    tool(STAR, f"STAR --runThreadN 4 --genomeDir index/star --outTmpDir /tmp/star --readFilesIn {fq} --outFileNamePrefix results/STAR/{s}_ --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes Standard --limitBAMsortRAM 1000000000")
    tool("qualimap:2.2.2c--hdfd78af_2", f"qualimap rnaseq -outdir results/qualimap/{s} -a proportional -bam results/STAR/{s}_Aligned.sortedByCoord.out.bam -p strand-specific-reverse -gtf {ref}chr1-hg19_genes.gtf --java-mem-size=2500M")
    tool(SALMON, f"salmon quant -i index/salmon -l A -r {fq} -o results/salmon/{s} --useVBOpt --validateMappings -p 1")

# Gather everything with MultiQC.
with open("multiqc_config.yaml", "w") as file:
    file.write('extra_fn_clean_exts: [".subset"]\nno_version_check: true\n')
tool("multiqc:1.33--pyhdfd78af_0", "multiqc -n report -o multiqc results")
gathered = pd.read_table("multiqc/report_data/multiqc_general_stats.txt")
print(f"{len(gathered)} samples, {gathered.shape[1] - 1} numbers for each")

# Put the samples side by side.
small = pd.DataFrame({"sample": gathered.Sample, "million_reads": gathered["fastqc-total_sequences"].round(3), "duplicates": gathered["fastqc-percent_duplicates"].round(1), "gc": gathered["fastqc-percent_gc"].round(0),
                      "star": gathered["star-uniquely_mapped_percent"].round(2), "salmon": gathered["salmon-percent_mapped"].round(2), "bias": gathered["qualimap_rnaseq-5_3_bias"].round(2)})
for r in small.itertuples():
    print(f"{r.sample}: STAR {r.star:.1f}%, Salmon {r.salmon:.1f}%, duplicates {r.duplicates:.1f}%, GC {r.gc:.0f}%, bias {r.bias:.2f}")
def points(parts, title, xlabel, ylabel, file):
    fig, ax = plt.subplots(figsize=(8, 5))
    for name, (x, y) in parts.items():
        ax.scatter(x, y, label=name, s=12)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.legend()
    plt.savefig(file)
def mapped(rows, title, file):
    points({"STAR": (rows["sample"], rows.star), "Salmon": (rows["sample"], rows.salmon)}, title, "Sample", "Percent of reads", file)
mapped(small, "Reads that found a place, small files", "small.svg")

# Read the course's report of all the reads.
zipfile.ZipFile("data/full_report.zip").extractall("data")
page = open("data/multiqc_report_rnaseq.html", encoding="utf-8").read()
stats = page.split('id="general_stats_table"')[1].split("</table>")[0]
rows = []
for row in stats.split('data-original-sn="')[1:]:
    found = [re.search(r'class="val">([\d.]+)', cell) for cell in row.split("<td")[1:]]
    v = [float(f[1]) if f else None for f in found]
    rows.append({"sample": row.split('"')[0], "million_reads": v[10], "duplicates": v[6], "gc": v[7], "star": v[4], "salmon": v[2], "bias": v[0]})
full = pd.DataFrame(rows)
for r in full.itertuples():
    print(f"{r.sample}: {r.million_reads:.1f} million reads, STAR {r.star:.1f}%, Salmon {r.salmon:.1f}%, duplicates {r.duplicates:.1f}%")
mapped(full, "Reads that found a place, all reads", "full.svg")

# Judge every sample.
origin = pd.read_table("multiqc/report_data/qualimap_genomic_origin.txt", index_col="Sample")[["Exonic", "Intronic", "Intergenic"]]
origin = origin.div(origin.sum(axis=1), axis=0).mul(100).round(1).rename(columns=str.lower)
def yes(ok):
    return ["yes" if v else "no" for v in ok]
judged = pd.DataFrame({"sample": small["sample"], "mapped": yes(small.star >= 75), "exons": yes(origin.exonic > 60), "no_dna": yes(origin.intergenic < 30), "no_bias": yes((small.bias > 0.5) & (small.bias < 2))})
for r in judged.itertuples():
    print(f"{r.sample}: enough mapped {r.mapped}, mostly exons {r.exons}, no DNA {r.no_dna}, no bias {r.no_bias}")

# Look for contamination and bias.
points({place: (origin.index, origin[place]) for place in origin}, "Where the reads fall", "Sample", "Percent of alignments", "origin.svg")
places = origin.stack().rename("percent").rename_axis(["sample", "place"]).reset_index()
places.insert(0, "id", places["sample"] + ", " + places.place)
curves = {}
for s in samples:
    rows = pd.read_table(f"results/qualimap/{s}/raw_data_qualimapReport/coverage_profile_along_genes_(total).txt", comment="#", names=["position", "depth"])
    curves[s] = (rows.position, rows.depth / rows.depth.mean())
points(curves, "Coverage along the genes", "Position in the gene, % from the 5' end", "Coverage (1 = average)", "coverage.svg")

small.to_csv("small.csv", index=False)
full.to_csv("full.csv", index=False)
places.to_csv("origin.csv", index=False)
judged.to_csv("judged.csv", index=False)
