# Spike: counters for very many groups of reads

The record of the measurement behind [docs/decisions/0003-strata.md](../../docs/decisions/0003-strata.md), which chose the three forms that the counts of a group of reads go through in [`damageprofiler_core::strata`](../../crates/damageprofiler-core/src/strata.rs).

[make_contigs.py](make_contigs.py) writes SAM text with as many reference sequences and reads as it is told:

```sh
python3 spikes/strata/make_contigs.py 1000000 4000000 | samtools view -b -o as-made.bam -
samtools sort -o sorted.bam as-made.bam
```

The reads are 30 to 75 random bases with an `MD` tag, three in ten with one mismatch. A fifth of them fall on the first hundred contigs and the rest are spread evenly, so that a reference of a million contigs gets nearly a million groups of three reads and a hundred groups of eight thousand. The numbers come from a fixed seed, so the file is the same every time.

Random bases use more cells of a count tensor per read than real reads do. The file is for timing and for memory, not for anything about damage. The decision record has the commands and the results.
