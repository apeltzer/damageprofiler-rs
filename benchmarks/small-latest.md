# Small benchmark, latest record

Written by `cargo xtask bench --record` on 2026-12-19, from commit `f8c92d3`. Do not edit by hand. Every record is a row of [small-history.tsv](small-history.tsv); the method is in [README.md](README.md).

Machine: Apple M3 Max, 16 cores, 64 GB, macOS 27.2.1. Timed with hyperfine 2.0.0: 1 warm-up run and 10 timed runs per command, one command at a time, the input in the page cache.

| Input | Command | Wall time, mean ± sd (s) | Min to max (s) | User (s) | System (s) | Peak memory (MB) | Times the original's wall time |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `jk2067` | `legacy` | 0.091 ± 0.002 | 0.090 to 0.095 | 0.088 | 0.002 | 10.0 | not measured |
| `jk2067` | `profile` | 0.103 ± 0.004 | 0.101 to 0.114 | 0.101 | 0.002 | 3.5 | not measured |
| `hg00096-chr20` | `legacy` | 3.51 ± 0.026 | 3.47 to 3.55 | 3.47 | 0.039 | 104.4 | not measured |
| `hg00096-chr20` | `profile` | 4.00 ± 0.034 | 3.95 to 4.06 | 3.96 | 0.035 | 3.7 | not measured |

## Inputs

- `jk2067`: Ancient human, 125,285 reads, 6.3 MB; `data/jk2067/JK2067.bam`
- `hg00096-chr20`: Modern human, 2,931,500 reads of 100 bases, 318 MB; `data/hg00096-chr20/HG00096.chrom20.bam`

## Commands

- `legacy`, damageprofiler-rs 0.0.0: `./damageprofiler-rs legacy -i <input> -o <out>`. The same text files and `dmgprof.json`, byte for byte. No log and no plots yet (M3).
- `profile`, damageprofiler-rs 0.0.0: `./damageprofiler-rs profile -i <input> -o <out>`. This tool's own tables; nothing to compare the output with.

The original tool was left out of this record (`--without-original`): there is nothing to set this tool's times against, and the output of `legacy` was not compared with the original's in this run.

## Peak memory, checked

One more run of each command under `/usr/bin/time -l`, next to the largest value hyperfine saw.

| Input | Command | hyperfine (MB) | time -l (MB) |
| --- | --- | ---: | ---: |
| `jk2067` | `legacy` | 10.0 | 9.9 |
| `jk2067` | `profile` | 3.5 | 3.5 |
| `hg00096-chr20` | `legacy` | 104.4 | 104.3 |
| `hg00096-chr20` | `profile` | 3.7 | 3.7 |
