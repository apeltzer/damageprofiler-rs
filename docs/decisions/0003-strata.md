# 0003: Groups of reads are counted in three forms, small first, and shared between threads when they are many

| | |
| --- | --- |
| Status | Accepted on 2026-12-19 |
| Issue | M2-03 |
| Question | [PLAN.md](../../PLAN.md), section 8: "Strata are allocated on first use and stored sparsely, so a reference with a million contigs costs memory only for contigs that have reads" |
| Code | [`damageprofiler_core::strata`](../../crates/damageprofiler-core/src/strata.rs), [`counts`](../../crates/damageprofiler-core/src/counts.rs), [`grouping`](../../crates/damageprofiler-core/src/grouping.rs) |
| Evidence | The tables below; the generator of the test input in [spikes/strata](../../spikes/strata) |

## Decision

- **One pass.** `profile --by` and `legacy -s/-sf` count every group of reads in the one pass over the input. The number of a read's group is looked up from its reference sequence and read group; no name is compared per read.
- **Three forms for the counts of a group** ([`Stratum`](../../crates/damageprofiler-core/src/strata.rs)), each chosen by what has gone into the group so far:
  1. *A list of the cells in use*, four bytes per entry. The first 512 entries are only written down. After that the list is kept in order, a known cell is found by halving and counted up in place, and new cells are collected at the end and sorted in together.
  2. *A 16-bit number for every cell*, once more than an eighth of the cells are in use. That is a quarter of the full size and as fast to count into.
  3. *A 64-bit number for every cell*, which is what a run without groups counts into, once a cell has been counted more than 65,535 times.
- **Histograms** of lengths, edit distances and clipped bases keep up to eight distinct values as a list of the values and become an array only after that.
- **Threads.** Every worker counts into a map of its own. A map that holds more than its share of 256 MB (at least 8 MB) hands all its groups over to one store that the workers share, in 64 parts with a lock each. At the end everything is in that store once.
- **Output.** Tables and the summary file are written as a stream, one group at a time, so that the text of a million groups is never in memory.
- **The path without groups is untouched.** `Counts` is the same type with the same code as before; the form of a group is looked at once per read, not once per column.

## Setting

Apple M3 Max (12 performance and 4 efficiency cores, 64 GB), macOS 27.2.1. rustc 1.100.1, release profile of the workspace. Wall-clock seconds; peak memory is the maximum resident set size that `/usr/bin/time -l` reports. Linux was not measured.

Three inputs:

- `HG00096.chrom20` (dataset `hg00096-chr20`): 2,931,500 records of 100 bases on one reference sequence, three read groups.
- `JK2067` (dataset `jk2067`): 125,285 ancient reads on 76 of the 86 sequences of the header.
- Made-up reads on many contigs ([spikes/strata/make_contigs.py](../../spikes/strata/make_contigs.py)): 4,000,000 reads of 30 to 75 random bases with `MD` tags, a fifth of them on the first hundred contigs and the rest spread evenly. On 1,000,000 contigs that gives 958,968 groups, 3.3 reads on average and 8,000 in each of the hundred. On 20,000 contigs it gives 160 reads per group. Each as a BAM file in the order the reads were made in, and sorted by coordinate.

## What a group needs

The cells of a tensor fill slowly. `JK2067` by reference, window of 25 positions (6,000 cells), rows of a group in `counts.tsv`:

| Reads in the group | 1 | 10 | 35 | 478 | 5,081 | 10,062 | 125,285 (all) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Rows | 50 | 326 | 499 | 931 | 1,443 | 1,765 | 3,044 |

So a list is the right form for a group of a few hundred reads, and there is no group for which an eighth of the cells would be too few to say that it has grown up.

| Form | Window of 25 | Window of 100 (`legacy`) |
| --- | ---: | ---: |
| List | 4 bytes per increment up to 512, then 5 bytes per cell in use; at most 3.8 kB | at most 15 kB |
| 16 bits | 12 kB | 48 kB |
| 64 bits | 48 kB | 192 kB |

## Runs without many groups are not slower

Mean of 5 runs, against the commit before this change.

| | Before | After |
| --- | ---: | ---: |
| `profile`, `HG00096.chrom20`, 1 thread | 3.900 ± 0.021 | 3.932 ± 0.025 |
| … `--by reference` (1 group) | | 3.972 ± 0.011 |
| … `--by reference,read-group` (3 groups) | | 4.080 ± 0.012 |
| `legacy`, 1 thread | 3.642 ± 0.013 | 3.585 ± 0.003 |
| `profile`, 16 threads | 0.333 ± 0.013 | 0.338 ± 0.010 |
| … `--by reference,read-group` | | 0.360 ± 0.007 |
| `legacy`, 16 threads | 0.332 ± 0.010 | 0.345 ± 0.018 |

Peak memory is unchanged (4 to 5 MB with one thread). The 0.8% of `profile` on one thread is within two standard deviations; if it is real, it is the list of a few values in the histograms, which this file has for lengths and edit distances.

## Many groups

`profile --by reference` on the made-up reads. `--min-reads-per-stratum` was set so that only the hundred large groups, or none, are in the tables; the last row shows why.

| Contigs | Order | | 1 thread | Peak | 16 threads | Peak |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 1,000,000 | sorted | without `--by` | 3.32 | 384 MB | 0.55 | 412 MB |
| | sorted | `--by reference` | 5.32 | 2,242 MB | 1.60 | 2,377 MB |
| | as made | `--by reference` | 7.12 | 2,410 MB | 3.22 | 3,035 MB |
| 20,000 | sorted | without `--by` | 3.00 | 13 MB | 0.28 | 27 MB |
| | sorted | `--by reference` | 4.58 | 314 MB | 0.48 | 349 MB |
| | as made | `--by reference` | 5.90 | 525 MB | 1.65 | 909 MB |
| 1,000,000 | sorted | `--by reference`, every group in the tables | | | 67.1 | 2,371 MB |

- **A header of a million sequences costs 384 MB before a read is counted.** That is the header as noodles and this tool keep it, and is not part of this change.
- **A group of three reads takes about 1.9 kB**: (2,242 − 384) MB for 958,968 groups. Roughly 1.3 kB of that is the list of cells, a hundred entries per read.
- **A group of 160 reads takes about 15 kB**, which is the 16-bit form and its histograms.
- **Unsorted input costs more with several threads**, because the reads of one group arrive at many workers, each of which starts a group of its own until the maps are handed over.
- **Writing every group is the expensive part.** With the default `--min-reads-per-stratum 1`, the million groups make 11.9 GB of tables (4.3 GB `counts.tsv`, 3.0 GB `composition.tsv`, 2.7 GB `frequencies.tsv`, 2.2 GB in the summary file) and the run takes 67 s instead of 1.6 s. Memory does not grow with it. About 12 kB of output per group at a window of 25.

`legacy -sf` with the first 10,000 contig names on the million-contig file, 100,000 files written:

| | 1 thread | Peak | 16 threads | Peak |
| --- | ---: | ---: | ---: | ---: |
| Before | 30.4 | 3,983 MB | | |
| After | 13.1 | 434 MB | 11.7 | 432 MB |

The files are identical. Most of the time that is left goes into writing them. With the 86 names of `JK2067` the files are identical as well; memory went from 35 MB to 6 MB on one thread and from 93 MB to 27 MB on sixteen, and the time from 0.22 s to 0.28 s on one thread, because groups of some thousand reads now stay in the list for longer than they stayed anywhere before.

## How the forms were arrived at

One thread, sorted input.

| | 1,000,000 contigs | Peak | 20,000 contigs | Peak |
| --- | ---: | ---: | ---: | ---: |
| List of 8-byte pairs, each new cell inserted in order; then 64 bits; histograms as arrays | 11.14 | 4,175 MB | | |
| 4-byte entries, new cells collected and sorted in; list up to a quarter of the cells; then 64 bits; histograms with few values | 9.41 | 2,151 MB | 6.09 | 167 MB |
| The first 256 entries not in order; list up to an eighth; then 16 bits | 7.08 | 2,280 MB | 4.80 | 312 MB |
| The first 512 entries not in order (as built) | 5.32 | 2,242 MB | 4.58 | 314 MB |

And the share of cells at which a list becomes a tensor of 16 bits, everything else as built:

| Share | 1,000,000 contigs | Peak | 20,000 contigs | Peak |
| --- | ---: | ---: | ---: | ---: |
| Never | 5.75 | 2,242 MB | 6.21 | 165 MB |
| 1/8 (as built) | 5.33 | 2,231 MB | 4.77 | 316 MB |
| 1/64 | 5.50 | 2,736 MB | 3.69 | 322 MB |

- **Inserting each new cell in order was the cost of the first form**: with three reads per group nearly every column is a new cell.
- **A list that is searched costs about twice the time per read** of a tensor (6.21 s against 3.00 s without groups, for groups that stay lists). An eighth was kept all the same: real reads fill cells far more slowly than these random ones, so with a smaller share a group of twenty real reads would take 12 kB instead of 2 kB, and a million such groups 12 GB instead of 2 GB.
- **Two attempts to put the list inside `Counts` itself** were dropped before any of this: a run without groups became 4 to 6% slower with an enum of the two forms, and 1 to 3% with an empty array as the sign of a list. Hence separate types.

## Consequences

- **Memory with groups** is that of every group once, in the form it has grown to, plus what the workers hold before they hand over: at most 256 MB together, or 8 MB each with more than 32 workers.
- **Many groups of middle size are the expensive case**: 12 kB each from a few hundred reads on, 48 kB each past 65,535 counts in a cell. A million contigs with thousands of reads each need tens of gigabytes. Nothing in this design gets around that; it is the size of a profile per contig.
- **`--min-reads-per-stratum` saves output, not memory.** A group has to be counted before its size is known.
- **The result does not depend on the forms**, on the threads or on when a map was handed over: all of it is integer addition, and the tests compare each group with a run on the reads of that group alone ([`groups_of_reads.rs`](../../crates/damageprofiler-core/tests/groups_of_reads.rs)), with room for groups set so low that every read is handed over.
- **`legacy` hands out its groups one at a time**, each at full size only while its files are written.

## Not measured

- Linux, and machines with other numbers of cores.
- Real data with very many contigs, such as a metagenomic assembly. It comes with the benchmark data of M7; the figures above are from random reads, which use more cells per read than real ones.
- Windows other than 25 and 100, and reads longer than 100 bases.
- Many groups together with `-r` for reads without `MD` tags, where unsorted input also makes each worker load reference sequences again and again.

## Left for later

- Two-byte entries while the list is not in order would halve the smallest groups; the fixed part of a small group (the struct and four histograms, about 600 bytes) could be made smaller as well.
- A leaner header for references with very many sequences.
- The files are written one after the other, so every group is brought to its full size six times. One pass over the groups that writes all files at once would take most of the 67 s out of the last row of the table above.
- A default for `--min-reads-per-stratum` above 1 would spare the tables of a metagenome their millions of one-read groups; it is 1 so that nothing is left out without having been asked for.

## Reproduce

Needs samtools and the datasets (`cargo xtask data fetch hg00096-chr20 jk2067`). From the repository root:

```sh
cargo build --release -p damageprofiler-rs
BIN=target/release/damageprofiler-rs
mkdir -p target/strata

# 1,000,000 contigs; 20000 for the other input
python3 spikes/strata/make_contigs.py 1000000 4000000 | samtools view -b -o target/strata/as-made.bam -
samtools sort -o target/strata/sorted.bam target/strata/as-made.bam

/usr/bin/time -l $BIN profile -i target/strata/sorted.bam -o target/strata/out
/usr/bin/time -l $BIN profile -i target/strata/sorted.bam -o target/strata/out \
    --by reference --min-reads-per-stratum 1000 --threads 16

seq 0 9999 | sed 's/^/contig_/' > target/strata/names.txt
/usr/bin/time -l $BIN legacy -i target/strata/sorted.bam -o target/strata/legacy -sf target/strata/names.txt
```
