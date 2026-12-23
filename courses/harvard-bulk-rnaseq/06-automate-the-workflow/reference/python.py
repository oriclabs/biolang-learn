"""The lesson in Python with pandas, written by us. The tools run in their containers, so Docker or
Podman must be running. Run from the lesson's folder, with data/ beside it."""
import datetime
import os
import subprocess
import zipfile
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

# Unpack the reads and the genome.
zipfile.ZipFile("data/unix_lesson.zip").extractall("data")
ref, raw = "data/unix_lesson/reference_data/", "data/unix_lesson/raw_fastq/"
for folder in ["index", "logs", "done", "results/fastqc", "results/STAR", "results/qualimap", "results/salmon"]:
    os.makedirs(folder)

# Write down the settings once.
genome, genes = f"{ref}chr1.fa", f"{ref}chr1-hg19_genes.gtf"
at_once = 2
runtime = os.environ.get("CONTAINER", "docker")
tools = {"fastqc": "fastqc:0.12.1--hdfd78af_0", "star": "star:2.7.11b--h5ca1c30_8", "qualimap": "qualimap:2.2.2c--hdfd78af_2",
         "salmon": "salmon:1.10.3--h45fbf2d_5", "gffread": "gffread:0.12.7--h077b44d_6"}
for tool in tools:
    print(tool, tools[tool].split(":")[1].split("--")[0])

# Run a step only when it is not done.
def run_step(sample, name, command):
    mark = f"done/{sample}.{name}"
    if os.path.exists(mark):
        return "kept"
    run = subprocess.run([runtime, "run", "--rm", "-v", f"{os.getcwd()}:/work", "-w", "/work", f"quay.io/biocontainers/{tools[name]}", *command.split()], capture_output=True, text=True)
    with open(f"logs/{sample}.log", "a") as log:
        log.write(f"{datetime.datetime.now()} {tools[name]}\n{command}\n{run.stdout}{run.stderr}\nexit code {run.returncode}\n\n")
    if run.returncode != 0:
        return "failed"
    open(mark, "w").close()
    return "made"

# Prepare the indexes.
index = {"star": f"STAR --runMode genomeGenerate --runThreadN 4 --genomeDir index/star --outTmpDir /tmp/star --genomeFastaFiles {genome} --sjdbGTFfile {genes} --sjdbOverhang 99 --genomeSAindexNbases 12 --genomeSAsparseD 4 --limitGenomeGenerateRAM 3000000000 --outFileNamePrefix index/star_",
         "gffread": f"gffread -w index/transcripts.fa -g {genome} {genes}",
         "salmon": "salmon index -t index/transcripts.fa -i index/salmon -k 31"}
for name, command in index.items():
    print(f"index, {name}: {run_step('index', name, command)}")

# Write the workflow for one sample.
def process(fq):
    sample = os.path.basename(fq).replace(".subset.fq", "")
    steps = {"fastqc": f"fastqc -o results/fastqc {fq}",
             "star": f"STAR --runThreadN 2 --genomeDir index/star --outTmpDir /tmp/star --readFilesIn {fq} --outFileNamePrefix results/STAR/{sample}_ --outSAMtype BAM SortedByCoordinate --outSAMunmapped Within --outSAMattributes Standard --limitBAMsortRAM 1000000000",
             "qualimap": f"qualimap rnaseq -outdir results/qualimap/{sample} -a proportional -bam results/STAR/{sample}_Aligned.sortedByCoord.out.bam -p strand-specific-reverse -gtf {genes} --java-mem-size=1500M",
             "salmon": f"salmon quant -i index/salmon -l A -r {fq} -o results/salmon/{sample} --useVBOpt --validateMappings -p 1"}
    state = {"sample": sample}
    for name, command in steps.items():
        state[name] = "not run" if "failed" in state.values() else run_step(sample, name, command)
    return state
def tell(r):
    print(f"{r['sample']}: fastqc {r['fastqc']}, star {r['star']}, qualimap {r['qualimap']}, salmon {r['salmon']}")

# Try it on one sample.
reads = [f"{raw}{s}.subset.fq" for s in ["Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3"]]
tell(process(reads[0]))

# Run it on all samples, two at a time, with a damaged file among them.
with open(reads[2]) as whole, open(f"{raw}Damaged.subset.fq", "w", newline="\n") as part:
    part.write(whole.read(20050))
with ThreadPoolExecutor(at_once) as pool:
    states = list(pool.map(process, [*reads, f"{raw}Damaged.subset.fq"]))
for r in states:
    tell(r)

# See why the file failed.
print(next(line for line in open("logs/Damaged.log") if "truncated" in line).split("Exception: ")[-1].strip())

# Collect the counts of the samples that worked.
good = [r["sample"] for r in states if r["salmon"] in ("made", "kept")]
counts = pd.DataFrame({s: pd.read_table(f"results/salmon/{s}/quant.sf", index_col="Name").NumReads for s in good})
print(f"{len(counts)} transcripts in {len(good)} samples")
for s in good:
    print(f"{s}: {counts[s].sum():.0f} reads counted")

pd.DataFrame(states).to_csv("states.csv", index=False)
counts.sort_index().rename_axis("transcript").to_csv("counts.csv")
