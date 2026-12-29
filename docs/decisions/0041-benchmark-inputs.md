# 0041: The inputs of the benchmark

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M7-03 |
| Question | How the timed files are made from public data, so that others get the same ones |
| Code | [`benchmarks/prepare.sh`](../../benchmarks/prepare.sh), [`xtask/src/bench/inputs.rs`](../../xtask/src/bench/inputs.rs) |
| Result | [`benchmarks/inputs.md`](../../benchmarks/inputs.md) |

## Decided

- **`cargo xtask bench prepare` makes every input** from the downloads of `data/datasets.toml`, with programs of the locked environment `data`. An input is made again when its recipe changes.
- **Raw reads are mapped as the DamageProfiler paper describes**: AdapterRemoval, `bwa aln -n 0.01 -l 1024 -o 2`, mapping quality of at least 25, duplicates removed with Picard. The versions are current ones, not those of 2018.
- **The wolf and the barley are mapped with `bwa mem`**, and of the barley only the first 5 million pairs are taken. The paper's settings of `bwa aln` need hours for them, and neither is a sample of the paper.
- **Merging has a fixed seed.** Where two mates disagree with the same quality, AdapterRemoval picks a base at random, seeded by the clock. The number of reads of `tu7` changed by one or two from run to run. It takes a seed with one thread only, so each run of a sample is merged by a process of its own.
- **Motala12 comes from the Sequence Read Archive's copy** of the submitted BAM file, which has the same alignments. On 110,887 reads, flags, positions, CIGAR strings, bases and qualities were the same as in the submitted file. The copy has no read names and no `MD` tags: reads are numbered, and `samtools calmd` writes the tags. Read out sequence by sequence, the archive of Motala12 leaves out 25 of 94.8 million mapped reads, nearly all on short unplaced sequences.
- **`--verify` runs DamageProfiler 1.1 and `legacy` on an input** and compares the nine text files and `dmgprof.json` byte for byte. This is the run on each prepared file that the plan asks for.
- **The single-stranded library is Gretzinger et al. 2022, individual I20653.** The archive states the protocol, and the reads show C>T at both ends. The paper says that its single-stranded libraries had no UDG treatment, but these reads look treated: C>T falls from 15.6% at the first 5′ base to 1.0% at the second.
- **CRAM input has the name `reads.bam`**, so that the commands are the same. Our program goes by the content. DamageProfiler 1.1 goes by the end of the name, so `--verify` gives both the file as `reads.cram`.

## Differences from the paper's files

| Input | The paper | Here |
| --- | --- | --- |
| `tu7`, `jk2134` | 0.7 MB and 1.5 MB | The same to within 5% |
| `jorgen533` | 9.6-fold, 21.6 MB; it does not say which of four runs | The run without UDG, 0.8 MB |
| `motala12` | 5.5 GB, mapped with EAGER | The authors' own mapping, 5.9 GB |
| `loschbour` | 50.7 GB | Not among the timed files |
| `calculus-b61` | Mapped with MALT to all complete microbial genomes of 2018 | Mapped with bwa to the eight species the paper lists |

## Left out

- **Loschbour**, 870 million reads in 50.7 GB. Timing it five times with every tool takes too long. It and the whole of Motala12 were [run once](../benchmarks.md#whole-genomes) for the release.
- **Timing the whole of Motala12.** Some originals need hours for 94.8 million reads, so the timed files have 1 million and, for the series on size and threads, 10 million of them. DamageProfiler 1.1 and `legacy` are compared on the whole.
- **A file replicated beyond 2^31 reads:** `cargo xtask scale` covers more than 2^31 records with a stream.
- **MALT, strobealign, mapAD and circularmapper.** The recipes cover the paper's four mappers.
