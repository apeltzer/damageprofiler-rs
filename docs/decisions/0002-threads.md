# 0002: One reading thread, a pool of counting threads, crossbeam-channel between them

| | |
| --- | --- |
| Status | Accepted on 2026-12-19. The division of threads between unpacking and counting is replaced by [0007](0007-speed.md) |
| Issue | M2-01 |
| Question | [PLAN.md](../../PLAN.md), section 9: "Threads: `rayon` or `crossbeam-channel`, decided in M2-01 by measurement" |
| Code | [`damageprofiler_core::pool`](../../crates/damageprofiler-core/src/pool.rs) |
| Evidence | The tables below; the alternatives as a patch in [spikes/pool](../../spikes/pool) |

## Decision

- **Division of work.** The thread that starts the run reads records as the file stores them and puts them, 512 at a time, into a bounded queue. Worker threads take batches from it, decode the records, find the reference bases and count. Compressed input is unpacked by the multithreaded BGZF reader of noodles on threads of its own.
- **Channel.** The queue is a `crossbeam-channel`, on scoped threads of the standard library. The channels of the standard library were exactly as fast and rayon was 5 to 23% slower. `crossbeam-channel` is in the dependency tree in any case, because the BGZF reader of noodles uses it.
- **Option.** `-@/--threads N` in `profile` and `--threads N` in `legacy` give the number of threads at work. The default is 1, as in samtools, bwa and the three original tools, so a run never takes more of a shared machine than it was given. With one thread nothing is started and the calling thread does everything. With more, two further threads exist that mostly wait and are not counted: the calling thread, which passes the batches on, and the thread of noodles that reads the file.
- **Same output for any number.** Sums are kept per worker and added at the end. What depends on the order of the input is noted per batch and joined in the order of the batches. A failed run reports the error that comes first in the input.

## Setting

Apple M3 Max (12 performance and 4 efficiency cores, 64 GB), macOS 27.2.1. rustc 1.100.1, release profile of the workspace (thin LTO, one codegen unit). hyperfine 2.0.0 without a shell, warm-up runs first, the file in the page cache. Linux was not measured.

The input is `HG00096.chrom20` of the 1000 Genomes Project (dataset `hg00096-chr20` in [data/datasets.toml](../../data/datasets.toml)): a BAM file of 318 MB with 2,931,500 records, paired-end reads of 100 bases with `MD` tags. All times are wall-clock seconds.

## Where the time of one thread goes

Measured with the example [`phases`](../../crates/damageprofiler-core/examples/phases.rs), which stops after the named step. Mean of three runs.

| Up to and including | Seconds | Step alone |
| --- | ---: | ---: |
| Unpacking the BGZF blocks | 0.81 | 0.81 |
| Splitting the bytes into BAM records | 0.84 | 0.03 |
| Decoding each record into the record model | 1.36 | 0.52 |
| Reference bases from the `MD` tag | 1.44 | 0.08 |
| Walking the alignment and counting, as `legacy` does | 3.58 | 2.14 |
| The same as `profile` does | 3.92 | 2.48 |

Two things follow.

1. **Splitting records is nearly free, so one thread can read for many.** With the blocks unpacked on other threads, reading all raw records takes 0.81 s with one such thread, 0.41 s with two and 0.21 s with four. That is 14 million records per second from one reading thread; the twelve workers of a run with sixteen threads take 9 million.
2. **Decoding belongs to the workers.** Decoding and counting together are three quarters of the time. The I/O spike ([0001](0001-hts-library.md)) had found that extra unpacking threads stop helping after two when everything else stays on one thread; this is why.

Unpacking takes about a quarter of what decoding and counting take. The threads are divided accordingly: one unpacks for up to seven threads in total, a quarter of them from eight on.

## The three candidates

All three run the same worker code on the same batches; they differ in how a batch gets to a worker.

- **crossbeam-channel**: a bounded channel with many receivers for the batches, an unbounded one for what comes back.
- **Standard library**: `mpsc::sync_channel`, with the receiving end behind a mutex because it can have only one owner.
- **rayon**: `par_bridge` over an iterator that reads the batches, `fold` into one counter per piece of work, and the notes of all batches sorted at the end.

`legacy` on the input above, 15 runs each. The files of the three are identical.

| Threads | crossbeam-channel | Standard library | rayon |
| ---: | ---: | ---: | ---: |
| 2 | 2.803 ± 0.020 | 2.815 ± 0.022 | 3.020 ± 0.012 |
| 4 | 1.182 ± 0.008 | 1.182 ± 0.005 | 1.244 ± 0.007 |
| 8 | 0.531 ± 0.007 | 0.529 ± 0.009 | 0.584 ± 0.010 |
| 16 | 0.335 ± 0.006 | 0.337 ± 0.008 | 0.412 ± 0.007 |

Peak memory was the same for the two channels (8 MB with 2 threads, 30 MB with 16) and 22 to 32 MB for rayon, which gets a new buffer for every batch.

The two channels cannot be told apart. `crossbeam-channel` was taken because a queue with several receivers is what it is made for, where the standard library needs a lock around the receiving end, and because it costs no new crate.

rayon is slower at every thread count, and its form of the pool lacks two things the others have: notes are handed over only when the input is finished, and nothing bounds how far the reading runs ahead other than rayon's own scheduling. Both can be added, with a channel. The rayon variant is the plain one; a hand-written rayon scope was not tried.

## Batch size

`legacy`, 8 runs each. The queue holds one or two batches per worker.

| Threads | Records per batch | Queue ×1 | Queue ×2 | Peak memory (×1, ×2) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 256 | 3.612 | | 4.3 MB |
| 1 | 1024 | 3.613 | | 5.2 MB |
| 1 | 2048 | 3.592 | | 6.4 MB |
| 1 | 8192 | 3.614 | | 13.5 MB |
| 4 | 256 | 1.162 | 1.146 | 8.4, 9.1 MB |
| 4 | 1024 | 1.118 | 1.148 | 14.1, 16.6 MB |
| 4 | 2048 | 1.129 | 1.144 | 21.3, 26.6 MB |
| 4 | 8192 | 1.122 | 1.136 | 66.9, 87.7 MB |
| 16 | 256 | 0.332 | 0.329 | 18.7, 21.2 MB |
| 16 | 1024 | 0.326 | 0.329 | 36.7, 41.4 MB |
| 16 | 2048 | 0.332 | 0.333 | 56.5, 58.1 MB |
| 16 | 8192 | 0.345 | 0.345 | 152.6, 153.2 MB |

The standard deviations are 0.004 to 0.076 s. Time does not depend on the batch size in this range, memory does. A batch is 512 records, and it is closed early once it holds a quarter of a megabyte, so that long reads do not multiply the memory. The queue holds two batches per worker.

These figures were taken with a build that read the two values from the environment; the released code has them as constants (`BatchSize::DEFAULT` and the queue length in `pool::run`).

## Result

10 runs each, with the batch size and queue above.

| Threads | Unpacking + counting | `legacy` | Speed-up | CPU seconds, `legacy` | Peak memory, `legacy` | `profile` | Speed-up |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | the calling thread | 3.651 ± 0.081 | 1.0 | 3.65 | 4.5 MB | 3.914 ± 0.020 | 1.0 |
| 2 | 1 + 1 | 2.782 ± 0.020 | 1.3 | 3.74 | 8.2 MB | 3.098 ± 0.015 | 1.3 |
| 3 | 1 + 2 | 1.603 ± 0.036 | 2.3 | 4.16 | 10.0 MB | 1.733 ± 0.027 | 2.3 |
| 4 | 1 + 3 | 1.145 ± 0.015 | 3.2 | 4.37 | 11.5 MB | 1.233 ± 0.017 | 3.2 |
| 6 | 1 + 5 | 0.849 ± 0.002 | 4.3 | 4.15 | 11.1 MB | 0.833 ± 0.003 | 4.7 |
| 8 | 2 + 6 | 0.521 ± 0.008 | 7.0 | 4.03 | 18.2 MB | 0.560 ± 0.010 | 7.0 |
| 12 | 3 + 9 | 0.362 ± 0.007 | 10.1 | 4.18 | 24.0 MB | 0.382 ± 0.011 | 10.3 |
| 16 | 4 + 12 | 0.319 ± 0.006 | 11.4 | 4.63 | 29.2 MB | 0.327 ± 0.007 | 12.0 |

- **Two threads gain little**, because one of them unpacks, which is a quarter of the work, and the other does the rest.
- **With six threads the single unpacking thread is the limit**: 0.85 s is the 0.81 s that unpacking takes. The division could use a second unpacking thread from six on; it was left at eight, since the cost of counting will change in M2-07 and the division with it.
- **CPU time rises at sixteen threads**, where the four efficiency cores come into use. That they are the cause was not checked.
- **One thread is not slower than before the pool existed.** Against the commit before this change, `legacy` took 3.608 ± 0.012 s after and 3.681 ± 0.229 s before, `profile` 3.914 ± 0.027 s after and 4.097 ± 0.013 s before; on the 125,285 reads of `jk2067`, 95.6 ms after and 95.2 ms before. Peak memory rose from 3.6 MB to 4.5 MB, which is the one batch of raw records.

The plan's target is near-linear scaling up to eight threads; eight threads give seven times the speed of one. No comparison with the original tools is made here; that is the benchmark of M1-12 and M7.

## Consequences

- **A counter has two parts** (`pool::Counter`). Sums stay with the worker. What depends on the order of the input goes into a value per batch, and these are handed over in input order: the lengths `legacy` saw first, which decide the order of rows and the last digits of mean and standard deviation in `dmgprof.json` (D-19), its lists of reads with an unusable `MD` tag, and the ten skipped reads `profile` names. Anything new that depends on order has to go the same way.
- **Errors are ordered too.** Workers go on with the batches before a failed one and pass over those after it, and the run reports the earliest error. An error of the reader comes after the records read before it.
- **Records are read in two ways** (`RecordSource`): one decoded record at a time, or a batch of undecoded ones, which is what crosses threads. No noodles type shows in either.
- **The end of the input.** A file that was cut off gets a warning. When a run stops early, the end of a file is now looked up on disk instead of taken from what happened to be read, so the warning does not depend on the threads. For a stream that cannot be done: after a failed run on standard input with several threads, the warning may or may not appear.
- **Memory grows with the threads**, by the batches in flight: 4.5 MB with one thread, 29 MB with sixteen, on short reads.
- **Every worker has its own counters.** With `-s` or `-sf` and many names, and later with strata (M2-03), that multiplies: a set of `legacy` counters is 192 kB. Workers make the counters of a group when its first read arrives, which does not help when every worker sees every group. Bounding this is part of M2-03.
- **Reads without an `MD` tag**: every worker holds the reference sequence it works on. For sorted input that is one sequence, two while the workers cross from one to the next. For unsorted input each worker may hold another, and the sequences are read from the FASTA again and again, as on one thread.
- **SAM text** goes through the same pool. The reading thread splits lines, the workers parse them.

## Not measured

- Linux, and machines with other numbers of cores.
- Ancient DNA at scale: the short reads of `jk2067` and `jk2134` finish in a tenth of a second. Larger ancient files come with the benchmark data of M7.
- Input that needs the reference (no `MD` tag), SAM text, input from a pipe, long reads.
- A cold page cache and storage slower than a local SSD, where reading and not unpacking may be the limit.
- CRAM, which gets its own pool of containers in M2-05.

## Reproduce

Needs hyperfine 2 and the dataset (`cargo xtask data fetch hg00096-chr20`). From the repository root:

```sh
BAM=data/cache/datasets/hg00096-chr20/HG00096.chrom20.bam

# Where the time of one thread goes
cargo build --release -p damageprofiler-core --example phases
for phase in inflate raw "raw 1" "raw 2" "raw 4" record resolve-htsjdk dp11 native; do
    target/release/examples/phases $BAM $phase
done

# Result
cargo build --release
for threads in 1 2 3 4 6 8 12 16; do
    hyperfine --shell=none --warmup 1 --runs 10 --prepare "rm -rf /tmp/out" \
        "target/release/damageprofiler-rs legacy -i $BAM -o /tmp/out --threads $threads"
done

# The three candidates: the patch adds the other two, chosen by DPRS_POOL
git apply spikes/pool/other-pools.patch
cargo build --release
for pool in crossbeam std rayon; do
    hyperfine --shell=none --warmup 2 --runs 15 --prepare "rm -rf /tmp/out" \
        "env DPRS_POOL=$pool target/release/damageprofiler-rs legacy -i $BAM -o /tmp/out --threads 8"
done
git apply -R spikes/pool/other-pools.patch
```

The patch applies to the commit that added it. It is the record of this decision and is not kept up to date.
