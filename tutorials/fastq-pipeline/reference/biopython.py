# The FASTQ quality control tutorial with Biopython: the expected output.
# https://biolang.dev/docs/tutorials/fastq-pipeline.html
from statistics import fmean

from Bio import SeqIO
from Bio.SeqUtils import gc_fraction


def scores_of(read):
    return read.letter_annotations["phred_quality"]


# Biopython has no quality trimmer. This keeps a read up to the last place
# where 5 bases in a row have a mean quality of at least the threshold.
def trim_end(scores, threshold):
    for end in range(len(scores), 4, -1):
        if sum(scores[end - 5:end]) / 5 >= threshold:
            return end
    return 0


# Step 1: read the file
reads = list(SeqIO.parse("data/reads.fastq", "fastq"))
first = reads[0]
print(f"reads {len(reads)}")
print(f"first {first.id} length {len(first)}")
print(f"starts {first.seq[:20]}")

# Step 2: the quality letters are scores
scores = scores_of(first)
print(f"letters {''.join(chr(q + 33) for q in scores[:10])}")
print(f"scores {' '.join(str(q) for q in scores[:10])}")

# Step 3: what a score means
for q in [10, 20, 30]:
    print(f"Q{q} chance of error {10 ** (-q / 10):.4f}")

# Step 4: the mean quality of each read
means = [fmean(scores_of(r)) for r in reads]
for r, m in list(zip(reads, means))[:5]:
    print(f"{r.id} mean quality {m:.2f}")

# Step 5: how many reads are good
print(f"below 20: {sum(m < 20 for m in means)}")
print(f"20 to 30: {sum(20 <= m < 30 for m in means)}")
print(f"30 or more: {sum(m >= 30 for m in means)}")

# Step 6: trim the bad end of each read
trimmed = [r[:trim_end(scores_of(r), 20)] for r in reads]
print(f"read005 {len(reads[4])} bases, {len(trimmed[4])} after trimming")
print(f"reads trimmed {sum(len(t) < len(r) for r, t in zip(reads, trimmed))}")
print(f"bases removed {sum(len(r) - len(t) for r, t in zip(reads, trimmed))}")

# Step 7: keep the reads that are long and good enough
kept = [t for t in trimmed if len(t) >= 50 and fmean(scores_of(t)) >= 25]
print(f"kept {len(kept)} of {len(reads)}")

# Step 8: before and after
def report(name, records):
    every = [q for r in records for q in scores_of(r)]
    print(f"{name} reads {len(records)} bases {len(every)} mean quality {fmean(every):.2f}")

report("before", reads)
report("after", kept)
print(f"GC content {fmean(gc_fraction(r.seq) for r in kept) * 100:.2f}%")

# Step 9: save the clean reads
SeqIO.write(kept, "out/biopython-clean.fastq", "fastq")
print(f"saved {len(list(SeqIO.parse('out/biopython-clean.fastq', 'fastq')))} reads")
