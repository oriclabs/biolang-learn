# Automation without BioLang: the course's two scripts as Python functions, FastQC run on the
# computer and bwa, samtools and bcftools in their BioContainers images, run on every sample.
import glob
import gzip
import os
import shutil
import subprocess
import tarfile
import zipfile
import pandas as pd


def read_vcf(path):
    """The variants of a VCF file as a table: chrom, pos, ref and alt."""
    rows = [line.rstrip("\n").split("\t") for line in open(path) if not line.startswith("#")]
    return pd.DataFrame([r[:5] for r in rows], columns=["chrom", "pos", "id", "ref", "alt"])


# Write the quality control script.
# read_qc runs FastQC on every FASTQ file of a folder, saves the reports and puts their summaries
# into one file, with a message at each stage, as the course's read_qc.sh does.
def read_qc(folder, out, docs):
    print("Running FastQC ...")
    files = sorted(glob.glob(f"{folder}/*.fastq*"))
    os.makedirs(out, exist_ok=True)
    subprocess.run([os.environ.get("FASTQC", "fastqc"), "--quiet", "--outdir", out, *files], check=True, capture_output=True)
    print("Saving FastQC results...")
    for z in glob.glob(f"{out}/*.zip"):
        with zipfile.ZipFile(z) as f:
            f.extractall(out)
    print("Saving summary...")
    os.makedirs(docs, exist_ok=True)
    summaries = "".join(open(f, encoding="utf-8").read() for f in sorted(glob.glob(f"{out}/*/summary.txt")))
    with open(f"{docs}/fastqc_summaries.txt", "w", encoding="utf-8", newline="") as f:
        f.write(summaries)
    return summaries

# Run the quality control script.
read_qc("data", "results/fastqc_untrimmed_reads", "docs")
summary = open("docs/fastqc_summaries.txt", encoding="utf-8").read().splitlines()
print(f"{len(summary)} lines in docs/fastqc_summaries.txt")
print("\n".join(summary[:3]))
statuses = pd.read_csv("docs/fastqc_summaries.txt", sep="\t", names=["status", "module", "file"])
statuses["file"] = statuses["file"].str.replace(".fastq.gz", "", regex=False)
for s in ["PASS", "WARN", "FAIL"]:
    print(f"{s} {(statuses['status'] == s).sum()}")

# Get the genome and the small trimmed reads.
# As in the last lesson: the genome unpacked into data/ref_genome, the reads into
# data/trimmed_fastq_small.
os.makedirs("data/ref_genome", exist_ok=True)
with gzip.open("data/ecoli_rel606.fasta.gz", "rb") as f, open("data/ref_genome/ecoli_rel606.fasta", "wb") as out:
    shutil.copyfileobj(f, out)
with tarfile.open("data/sub.tar.gz") as tar:
    tar.extractall("data", filter="data")
os.rename("data/sub", "data/trimmed_fastq_small")
print("\n".join(sorted(os.listdir("data/trimmed_fastq_small"))))

# Find the tools.
# Each tool in its BioContainers image, at the course's versions; vcfutils.pl comes with bcftools
# and runs in a Perl image.
runtime = next((r for r in ["docker", "podman"] if shutil.which(r) and subprocess.run([r, "version"], capture_output=True).returncode == 0), None)
if runtime is None:
    raise SystemExit("No container runtime found: install Docker or Podman, and start it.")
pinned = {"bwa": "0.7.17--he4a0461_11", "samtools": "1.9--h10a08f8_12", "bcftools": "1.8--h4da6232_3", "perl": "5.32"}
image = {name: f"quay.io/biocontainers/{name}:{version}" for name, version in pinned.items()}
for i in image.values():
    subprocess.run([runtime, "pull", "-q", i], capture_output=True, check=True)
def run(tool, command):
    r = subprocess.run([runtime, "run", "--rm", "-v", f"{os.path.abspath('.')}:/data", "-w", "/data", image[tool], "sh", "-c", command],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"{tool} failed: {r.stderr}")
    return r
os.makedirs("results", exist_ok=True)
run("bcftools", "cp /usr/local/bin/vcfutils.pl results/vcfutils.pl")
print("\n".join(image.values()))

# Write the variant calling script.
# call_variants is the body of the course's loop: from the first file of a pair, the sample's
# name, the names of its files, and the seven commands of the last lesson.
genome = "data/ref_genome/ecoli_rel606.fasta"
def call_variants(fq1):
    print(f"working with file {fq1}")
    base = os.path.basename(fq1).removesuffix("_1.trim.sub.fastq")
    print(f"base name is {base}")
    fq1 = f"data/trimmed_fastq_small/{base}_1.trim.sub.fastq"
    fq2 = f"data/trimmed_fastq_small/{base}_2.trim.sub.fastq"
    sam = f"results/sam/{base}.aligned.sam"
    bam = f"results/bam/{base}.aligned.bam"
    sorted_bam = f"results/bam/{base}.aligned.sorted.bam"
    raw_bcf = f"results/bcf/{base}_raw.bcf"
    variants = f"results/vcf/{base}_variants.vcf"
    final_variants = f"results/vcf/{base}_final_variants.vcf"
    run("bwa", f"bwa mem {genome} {fq1} {fq2} > {sam}")
    run("samtools", f"samtools view -S -b {sam} > {bam}")
    run("samtools", f"samtools sort -o {sorted_bam} {bam}")
    run("samtools", f"samtools index {sorted_bam}")
    run("bcftools", f"bcftools mpileup -O b -o {raw_bcf} -f {genome} {sorted_bam}")
    run("bcftools", f"bcftools call --ploidy 1 -m -v -o {variants} {raw_bcf}")
    run("perl", f"perl results/vcfutils.pl varFilter {variants} > {final_variants}")
    return {"base": base, "variants": variants, "final_variants": final_variants}

# Run the variant calling script.
# The genome is indexed once, then each sample goes through the same steps.
run("bwa", f"bwa index {genome}")
for d in ["sam", "bam", "bcf", "vcf"]:
    os.makedirs(f"results/{d}", exist_ok=True)
samples = sorted(n for n in os.listdir("data/trimmed_fastq_small") if n.endswith("_1.trim.sub.fastq"))
called = [call_variants(f"data/trimmed_fastq_small/{n}") for n in samples]

# Count the variants of each sample.
# The course's answer counts the lines of each filtered VCF file that are not headers; pandas
# reads the files too, and the metadata gives each clone's generation.
def records(path):
    return sum(1 for line in open(path) if not line.startswith("#"))
for c in called:
    print(c["final_variants"])
    print(records(c["final_variants"]))
metadata = pd.read_csv("data/Ecoli_metadata_composite.csv", keep_default_na=False)
rows = []
for c in called:
    m = metadata[metadata["run"] == c["base"]].iloc[0]
    final = read_vcf(c["final_variants"])
    snps = int(((final["ref"].str.len() == 1) & (final["alt"].str.len() == 1)).sum())
    rows.append({"run": c["base"], "strain": m["strain"], "generation": int(m["generation"]), "mutator": m["mutator"],
                 "called": records(c["variants"]), "filtered": len(final), "snps": snps, "indels": len(final) - snps})
counts = pd.DataFrame(rows).sort_values("generation")
for r in counts.itertuples():
    print(f"{r.run} generation {r.generation} ({r.strain}, mutator {r.mutator}): {r.called} called, {r.filtered} after filtering, {r.snps} SNPs and {r.indels} indels")

# Save the results.
statuses.pivot(index="module", columns="file", values="status").reindex(statuses["module"].unique()).reset_index().to_csv("summaries.csv", index=False)
counts.to_csv("variant_counts.csv", index=False)
