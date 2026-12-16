# BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
# against BioLang reading the same files, from Python. Needs Docker (or Podman, Singularity or Apptainer).
import sys

import biolang as bl

# Docker prints straight to the screen while pulling: print each line at once, so the lines stay in order.
sys.stdout.reconfigure(line_buffering=True)

# Step 1: find a container runtime
runtime = bl.container_available()
if runtime["runtime"] is None:
    sys.exit("No container runtime found: install Docker, Podman, Singularity or Apptainer, and start it.")
print(f"runtime: {runtime['runtime']}")

# Step 2: find the tools, and the versions this tutorial uses
pinned = {"seqkit": "2.14.0--hb192632_0", "samtools": "1.25--h9dcdb79_0"}
for name, version in pinned.items():
    info = bl.biocontainers_info(name)
    listed = [v["version"] for v in bl.biocontainers_versions(name)]
    # The description is Markdown; its line starting "> " says what the tool does.
    what = next(line for line in info["description"].splitlines() if line.startswith("> "))
    print(f"{info['name']}: {what[2:]}")
    print(f"  version {version}: {'listed' if version in listed else 'missing'}")

# Step 3: pull the images
seqkit = bl.tool_pull("seqkit", pinned["seqkit"])["image"]
samtools = bl.tool_pull("samtools", pinned["samtools"])["image"]
print(seqkit)
print(samtools)

# Step 4: run seqkit on the reads
run = bl.container_run(seqkit, "seqkit stats -T -a data/test_1.fastq.gz")
head, row = (line.split("\t") for line in run["stdout"].strip().splitlines())
field = dict(zip(head, row))
print(f"seqkit: {field['num_seqs']} reads, {field['sum_len']} bases, lengths {field['min_len']} to {field['max_len']}, GC {field['GC(%)']}%")

# Step 5: check it against BioLang
stats = bl.read_stats("data/test_1.fastq.gz")
gc = round(stats["gc_content"] * 100, 2)
print(f"read directly: {stats['total_reads']} reads, {stats['total_bases']} bases, lengths {stats['length']['min']} to {stats['length']['max']}, GC {gc}%")
same = (int(field["num_seqs"]), int(field["sum_len"]), int(field["min_len"]), int(field["max_len"]), float(field["GC(%)"])) \
    == (stats["total_reads"], stats["total_bases"], stats["length"]["min"], stats["length"]["max"], gc)
print(f"the same: {str(same).lower()}")

# Step 6: run samtools on the alignments, and check it too
flags = bl.container_run(samtools, "samtools flagstat data/test.paired_end.sorted.bam")["stdout"].splitlines()
count = lambda what: int(next(line for line in flags if what in line).split(" ")[0])
ours = bl.flagstat(bl.read_bam("data/test.paired_end.sorted.bam"))
print(f"samtools: {count(' in total')} reads, {count(' mapped (')} mapped, {count(' properly paired')} properly paired")
print(f"read directly: {ours['total']} reads, {ours['mapped']} mapped, {ours['proper_pair']} properly paired")
same = (count(" in total"), count(" mapped ("), count(" properly paired")) == (ours["total"], ours["mapped"], ours["proper_pair"])
print(f"the same: {str(same).lower()}")

# Step 7: save what the tools found
table = bl.to_table([
    {"tool": "seqkit", "measure": "reads", "value": int(field["num_seqs"])},
    {"tool": "seqkit", "measure": "bases", "value": int(field["sum_len"])},
    {"tool": "samtools", "measure": "reads", "value": count(" in total")},
    {"tool": "samtools", "measure": "mapped", "value": count(" mapped (")},
    {"tool": "samtools", "measure": "properly paired", "value": count(" properly paired")},
])
bl.write_csv(table, "out/python-tools.csv")
print(f"saved {bl.nrow(bl.read_csv('out/python-tools.csv'))} rows")
