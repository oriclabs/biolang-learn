# Attribution

**Text:** the tutorial "Streaming" of the BioLang documentation (https://www.biolang.dev/docs/tutorials/streaming.html), by ORIC Labs, MIT.

**Programs:** `formats/big_fastq` of biolang-samples, https://github.com/oriclabs/biolang-samples (MIT, ORIC Labs), at commit 8854498818fe6c798ff0ca5b6f582634db53b953. The C# program is its `Run()` written as a top-level program, as `dotnet run` needs.

**Data:** data/many_reads.fastq (20,000 reads, about 3 MB) is written by data/make_many_reads.py. GC rises along the file on purpose, so that the batches differ.
