"""The lesson in pandas and Matplotlib, written by us. Salmon runs in its container, so Docker or
Podman must be running. Run from the lesson's folder, with data/ beside it."""
import json
import os
import subprocess
import zipfile

import matplotlib.pyplot as plt
import pandas as pd

# Unpack the reads and the genome.
zipfile.ZipFile("data/unix_lesson.zip").extractall("data")
folder = "data/unix_lesson"
samples = ["Irrel_kd_1", "Irrel_kd_2", "Irrel_kd_3", "Mov10_oe_1", "Mov10_oe_2", "Mov10_oe_3"]
def read_one(path):
    return "".join(open(path).read().split("\n")[1:])
chr1 = read_one(f"{folder}/reference_data/chr1.fa")
print(f"chromosome 1: {len(chr1)} bases")

# Cut the transcripts out of the genome.
# A transcript is its exons, joined in order; on the minus strand, turned around.
turn = str.maketrans("ACGT", "TGCA")
parts = {}
for line in open(f"{folder}/reference_data/chr1-hg19_genes.gtf"):
    f = line.split("\t")
    if len(f) == 9 and f[2] == "exon":
        def named(key):
            return f[8].split(f'{key} "')[1].split('"')[0]
        parts.setdefault(named("transcript_id"), (named("gene_id"), f[6], set()))[2].add((int(f[3]), int(f[4])))
rows = []
for name, (gene, strand, exons) in sorted(parts.items()):
    seq = "".join(chr1[a - 1:b] for a, b in sorted(exons)).upper()
    rows.append({"transcript": name, "gene": gene, "exons": len(exons), "length": len(seq), "seq": seq.translate(turn)[::-1] if strand == "-" else seq})
transcripts = pd.DataFrame(rows)
print(f"{len(transcripts)} transcripts of {transcripts.gene.nunique()} genes")
os.makedirs("results")
def write_fasta(names, seqs, path):
    with open(path, "w", newline="\n") as f:
        f.writelines(f">{n}\n{s}\n" for n, s in zip(names, seqs))
write_fasta(transcripts.transcript, transcripts.seq, "results/human.fa")

# Build the index.
runtime = os.environ.get("CONTAINER", "docker")
def salmon(*arguments):
    subprocess.run([runtime, "run", "--rm", "-v", f"{os.getcwd()}:/work", "-w", "/work", "quay.io/biocontainers/salmon:1.10.3--h45fbf2d_5", "salmon", *arguments], check=True, capture_output=True)
salmon("index", "-t", "results/human.fa", "-i", "results/human_index", "-k", "31")

# Count the reads of every sample.
def quantify(index, out):
    results = {}
    for s in samples:
        salmon("quant", "-i", f"results/{index}", "-l", "A", "-r", f"{folder}/raw_fastq/{s}.subset.fq", "-o", f"results/{out}/{s}", "--useVBOpt", "--validateMappings", "-p", "1")
        about = json.load(open(f"results/{out}/{s}/aux_info/meta_info.json"))
        results[s] = {"library": about["library_types"][0], "reads": about["num_processed"], "percent": round(about["num_mapped"] / about["num_processed"] * 100, 1), "rows": pd.read_table(f"results/{out}/{s}/quant.sf")}
    return results
human = quantify("human_index", "human")
for s, r in human.items():
    print(f"{s}: {r['percent']:.1f}% of {r['reads']} reads mapped, library {r['library']}")

# Read what Salmon writes.
one = human["Mov10_oe_1"]["rows"]
top = one.nlargest(5, "TPM")
for r in top.itertuples():
    print(f"{r.Name}: length {r.Length}, {r.NumReads:.0f} reads, TPM {r.TPM:.0f}")
# TPM: reads for each base of the transcript, scaled so that a sample adds up to a million.
density = (one.NumReads / one.EffectiveLength).sum()
first = top.iloc[0]
by_hand = first.NumReads / first.EffectiveLength / density * 1e6
print(f"all TPM together: {one.TPM.sum():.0f}; {first.Name} by hand {by_hand:.0f}, by Salmon {first.TPM:.0f}")

# Add the gene that was put into the cells.
mouse = read_one("data/mouse_mov10.fa")
write_fasta([*transcripts.transcript, "mouse_Mov10"], [*transcripts.seq, mouse], "results/both.fa")
salmon("index", "-t", "results/both.fa", "-i", "results/both_index", "-k", "31")
both = quantify("both_index", "both")
mapping = pd.DataFrame([{"sample": s, "reads": human[s]["reads"], "human_only": human[s]["percent"], "with_mouse": both[s]["percent"]} for s in samples])
for r in mapping.itertuples():
    print(f"{r.sample}: {r.human_only:.1f}% before, {r.with_mouse:.1f}% after")
fig, ax = plt.subplots(figsize=(8, 5))
for column, label in [("human_only", "human only"), ("with_mouse", "with mouse Mov10")]:
    ax.scatter(mapping["sample"], mapping[column], label=label)
ax.set(title="Reads that found their transcript", xlabel="Sample", ylabel="Percent of reads")
ax.legend()
plt.savefig("mapped.svg")

# See where the added gene's reads had gone.
def reads_of(result, names):
    return round(result["rows"].query("Name in @names").NumReads.sum())
human_mov10 = transcripts.transcript[transcripts.gene == "MOV10"].tolist()
mov10 = pd.DataFrame([{"sample": s, "before": reads_of(human[s], human_mov10), "human": reads_of(both[s], human_mov10), "mouse": reads_of(both[s], ["mouse_Mov10"])} for s in samples])
for r in mov10.itertuples():
    print(f"{r.sample}: {r.before} reads before; now {r.human} human and {r.mouse} mouse")

# Add the transcripts up to genes.
gene_of = {**dict(zip(transcripts.transcript, transcripts.gene)), "mouse_Mov10": "mouse Mov10"}
counts = pd.DataFrame({s: r["rows"].groupby(r["rows"].Name.map(gene_of)).NumReads.sum() for s, r in both.items()}).round(3).sort_index().rename_axis("gene").reset_index()
print(f"{len(counts)} genes, {(counts[samples].sum(axis=1) > 0).sum()} with reads")

transcripts.drop(columns="seq").to_csv("transcripts.csv", index=False)
mapping.to_csv("mapping.csv", index=False)
mov10.to_csv("mov10.csv", index=False)
counts.to_csv("gene_counts.csv", index=False)
