# The Streaming tutorial with Biopython: the expected output.
# https://biolang.dev/docs/tutorials/streaming.html
from itertools import batched, islice
from statistics import fmean

from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

path = "data/many_reads.fastq"


def mean_quality(read):
    return fmean(read.letter_annotations["phred_quality"])


# Step 1: open the file and take a few reads
reads = SeqIO.parse(path, "fastq")
print(f"first {', '.join(r.id for r in islice(reads, 3))}")
print(f"next {next(reads).id}")

# Step 2: go through the whole file in batches
batches = count = bases = 0
for batch in batched(SeqIO.parse(path, "fastq"), 2000):
    batches += 1
    count += len(batch)
    bases += sum(len(r) for r in batch)
print(f"batches {batches}")
print(f"reads {count} bases {bases}")

# Step 3: does anything change along the file?
for number, batch in enumerate(batched(SeqIO.parse(path, "fastq"), 2000), start=1):
    quality = fmean(mean_quality(r) for r in batch)
    gc = fmean(gc_fraction(r.seq) for r in batch)
    print(f"batch {number} mean quality {quality:.2f} GC {gc * 100:.1f}%")

# Step 4: stop as soon as you have the answer
rich = next(r for r in SeqIO.parse(path, "fastq") if gc_fraction(r.seq) >= 0.7)
print(f"first read with 70% GC {rich.id}")

# Step 5: keep the good reads, from file to file
total = short = low = 0


def good_reads():
    global total, short, low
    for read in SeqIO.parse(path, "fastq"):
        total += 1
        if len(read) < 60:
            short += 1
        elif mean_quality(read) < 25:
            low += 1
        else:
            yield read


passed = SeqIO.write(good_reads(), "out/biopython-good.fastq", "fastq")
print(f"kept {passed} of {total}")
print(f"too short {short} low quality {low}")

# Step 6: check the new file
lengths = [len(r) for r in SeqIO.parse("out/biopython-good.fastq", "fastq")]
print(f"reads {len(lengths)} bases {sum(lengths)} shortest {min(lengths)}")
