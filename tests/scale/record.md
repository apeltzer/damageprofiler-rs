# More than 2^31 records

Written by `cargo xtask scale --record` on 2026-12-19. Do not edit by hand: run the command again.

The 125,285 records of `data/jk2067/JK2067.bam` (dataset `jk2067` of [data/datasets.toml](../../data/datasets.toml), SHA-256 `03d25b27c269d6f86e0ce8b9866fe641cc46ce674dc0f67740af53f3a673735c`) were given to the tool 17,141 times over, as one BAM stream on standard input: **2,147,510,185 records**, which is 26,538 more than the largest signed 32-bit integer, 2,147,483,647. The stream is put together while the tool reads it; nothing of that size is on disk.

DamageProfiler 1.1 was not run on this input, so nothing here is a comparison with it. It keeps one value per read in memory ([PLAN.md](../../PLAN.md), section 3), and a Java list holds at most 2,147,483,647 of them; that it cannot finish is concluded from that and was not tried.

## Result

Every count in the output for the 17,141 copies is the count of a run on a single copy times 17,141, and every frequency is the same to the last digit. Peak memory did not grow with the input.

| Command | Reads counted | Compared | Time | Peak memory | Peak memory, single copy |
| --- | ---: | --- | ---: | ---: | ---: |
| `profile` | 2,147,510,185 | 3,797 counts and 22,873 other values in 6 files, with the single copy | 181 s | 23.0 MB | 19.1 MB |
| `legacy --compat fixed` | 2,147,510,185 | 7,380 counts and 4,318 other values in 10 files, with the single copy | 162 s | 25.4 MB | 22.3 MB |
| `legacy` | 2,147,510,185 | 7 files the same as with `--compat fixed`, 3 as described below | 171 s | 25.4 MB | 21.3 MB |

A count is a field that holds a count other than zero for the single copy; the other values are positions, names and frequencies, which have to be equal. A count that is zero for the single copy has to be zero and is in neither number. The time includes putting the stream together, and it is one run, not a benchmark. Peak memory is the resident set size that `/usr/bin/time` reports; the run fails if it is more than 64 MB above that of the single copy.

## What was compared with the single copy

| Command | File | Columns with counts |
| --- | --- | --- |
| `profile` | `counts.tsv` | `count` |
| `profile` | `lengths.tsv` | `count` |
| `profile` | `edit_distance.tsv` | `count` |
| `profile` | `composition.tsv` | `A`, `C`, `G`, `T`, `N` |
| `profile` | `frequencies.tsv` | `A`, `C`, `G`, `T` |
| `profile` | `damageprofiler-rs.json` | every number under `reads`, `reads_forward`, `reads_reverse` |
| `legacy --compat fixed` | `lgdistribution.txt` | `Occurrences` |
| `legacy --compat fixed` | `misincorporation.txt` | the 26 from `A` to `S` |
| `legacy --compat fixed` | `DNA_composition_sample.txt` | `A`, `C`, `G`, `T`, `Total` |
| `legacy --compat fixed` | `DNA_comp_genome.txt` | none: frequencies only |
| `legacy --compat fixed` | `5pCtoT_freq.txt` | none: frequencies only |
| `legacy --compat fixed` | `3pGtoA_freq.txt` | none: frequencies only |
| `legacy --compat fixed` | `5p_freq_misincorporations.txt` | none: frequencies only |
| `legacy --compat fixed` | `3p_freq_misincorporations.txt` | none: frequencies only |
| `legacy --compat fixed` | `editDistance.txt` | `Occurrences`; rows compared in sorted order |
| `legacy --compat fixed` | `dmgprof.json` | every number under `lendist_fw`, `lendist_rv` |

In the JSON files the standard deviation of the read lengths is the one number that has to change: it is that of a sample, so with n reads in the single copy it becomes smaller by the factor sqrt(17141 (n - 1) / (17141 n - 1)). It has to be the expected value to within one part in 10^9. Mean, median, least and greatest length have to be the same.

## The default mode of `legacy`

`legacy` without `--compat fixed` writes `misincorporation.txt` as DamageProfiler 1.1 does, without a tab between two of its columns (D-02 in [docs/deviations.md](../../docs/deviations.md)), so the columns of that file cannot be told apart for numbers of this size. Its output for the 17,141 copies was therefore compared with that of `--compat fixed` for the same input:

- 7 files have to be the same byte for byte: `lgdistribution.txt`, `DNA_composition_sample.txt`, `DNA_comp_genome.txt`, `5pCtoT_freq.txt`, `3pGtoA_freq.txt`, `5p_freq_misincorporations.txt`, `3p_freq_misincorporations.txt`.
- `misincorporation.txt` has to be the same apart from tabs.
- `editDistance.txt` holds a zero for every distance (D-01), in an order that depends on the number of reads (D-19): it has to have the rows of the single copy, in any order.
- `dmgprof.json` has to hold the same numbers, apart from mean and standard deviation of the read lengths. DamageProfiler 1.1 counts every length once too often for them (D-03), which this mode reproduces with one addition per read. For this many reads the defect changes them by far less than one part in 10^6, and that is how close they have to be to the corrected ones. The median has to be the same.

The numbers of reads in the messages of all three commands were compared with those for the single copy as well.

## Setting

- damageprofiler-rs 0.0.0, built from this repository with `cargo build --release`; `--threads 16`
- Apple M3 Max, 16 cores, 64 GB, macOS 27.2.1
- `damageprofiler-rs profile -i - -o <folder> --threads 16`
- `damageprofiler-rs legacy --compat fixed -i /dev/stdin -o <folder> --threads 16`
- `damageprofiler-rs legacy -i /dev/stdin -o <folder> --threads 16`
