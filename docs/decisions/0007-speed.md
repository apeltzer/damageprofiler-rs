# 0007: Where the time went, what was changed for it, and threads divided by what a file's first records say

| | |
| --- | --- |
| Status | Accepted on 2026-12-19 |
| Issue | M2-07 |
| Question | [PLAN.md](../../PLAN.md), milestone M2: "Profiling and optimisation; criterion micro-benchmarks", with the candidate from M1-05 (the summary statistics of `dp-1.1`); and the division of threads that [0002](0002-threads.md) left to this issue: "the cost of counting will change in M2-07 and the division with it" |
| Code | [`counts.rs`](../../crates/damageprofiler-core/src/counts.rs), [`view.rs`](../../crates/damageprofiler-core/src/view.rs), [`view/native.rs`](../../crates/damageprofiler-core/src/view/native.rs), [`view/dp11.rs`](../../crates/damageprofiler-core/src/view/dp11.rs), [`source/fields.rs`](../../crates/damageprofiler-core/src/source/fields.rs), `Spare` and `RecordSizes` in [`source.rs`](../../crates/damageprofiler-core/src/source.rs), `add_repeatedly` in [`statistics.rs`](../../crates/damageprofiler-core/src/statistics.rs), `Threads::unpacking` in [`pool.rs`](../../crates/damageprofiler-core/src/pool.rs), [`benches`](../../benches) |
| Evidence | The tables below; the tests named in each section; the patch in [spikes/division](../../spikes/division) |

## Decision

- **Nothing that a run writes or says has changed.** Every file of both commands is the same, byte for byte, as with the build before this change: ten real datasets, six runs each (`profile` with windows of 7, 25 and 300 bases and with `--by reference,read-group`, `legacy` and `legacy --compat fixed`, with 1 to 4 threads). The 25 differential runs against DamageProfiler 1.1 still give identical files (290 of 290 files, D-11 as registered, and MultiQC reads the same from both).
- **One thread takes about half the time it took, and so do sixteen**, on reads of 100 bases with `MD` tags: `profile` takes 1.85 s on one thread where it took 3.97 s, and 0.163 s on sixteen where it took 0.341 s; `legacy` 1.95 s and 0.175 s where it took 3.68 s and 0.343 s. The steps are below, each with what it gained.
- **What is now in the code**, in the order of the work:
  1. What happens to a column of an alignment is looked up in tables, not decided by branches on the base.
  2. A sink says how far from the ends of a read it counts (`EventSink::window`), and the views report only those columns. Every base is still compared, for the edit distance.
  3. The bases and the `MD`, `RG` and `NM` tags of a BAM record are read by code of this project, and anything it does not expect is left to noodles *(yours)*.
  4. The buffers of `MD` and `RG` are kept from one record to the next.
  5. The counting path is compiled in line.
  6. The summary statistics of `dp-1.1` add a run of equal terms at once, to the bit what one addition after another gives.
  7. A worker borrows the reference sequence instead of taking a counted reference to it for every read.
  8. **The threads are divided by what the first megabyte of a BAM file says** *(yours)*: the share of the work that unpacking is estimated to be, from the packed bytes and the bases of a record. A stream gets a third.
- **Micro-benchmarks** with criterion are in the crate `benches`, which is not published and not run in CI *(yours)*.

Three of these are choices that you may want to overrule; they are marked *yours* below.

## Setting

As in [0002](0002-threads.md): Apple M3 Max (12 performance and 4 efficiency cores, 64 GB), macOS 27.2.1, rustc 1.100.1, the release profile of the workspace, hyperfine 2.0.0 without a shell, one warm-up run and five measured runs, the file in the page cache. Times are wall-clock seconds, mean ± standard deviation. Linux was not measured.

Three inputs:

- **`HG00096.chrom20`** (`hg00096-chr20` in [data/datasets.toml](../../data/datasets.toml)), the file of 0002: 318 MB, 2,931,500 records, paired reads of 100 bases with `MD` tags and many others.
- **JK2134 forty times over**: the BAM file of `jk2134-ena` concatenated forty times with `samtools cat`, 384 MB, 8,186,320 records of 51 bases on average. Ancient DNA has short reads, and a single copy finishes too fast to measure.
- **The same chromosome as CRAM 3.1**, written by samtools 1.25 with the GRCh37 chromosome 20 as reference (`modern.v31.cram`, made by [spikes/io-library/prepare.sh](../../spikes/io-library/prepare.sh)), read with `-r`.

"Before" is the build of the commit before this change, which has M2-06; "after" the build of this change.

## Where the time of one thread went

The example [`phases`](../../crates/damageprofiler-core/examples/phases.rs) stops after the named step; each step adds one thing to the one before. `HG00096.chrom20`, mean of three runs.

| Up to and including | Before | After | Step alone, before | Step alone, after |
| --- | ---: | ---: | ---: | ---: |
| Unpacking the BGZF blocks (`inflate`) | 0.801 | 0.811 | 0.801 | 0.811 |
| Splitting the bytes into BAM records (`raw`) | 0.840 | 0.839 | 0.039 | 0.028 |
| Decoding each record into the record model (`record`) | 1.361 | 1.124 | 0.521 | 0.285 |
| Reference bases from the `MD` tag, as `profile` (`resolve-native`) | 1.437 | 1.203 | 0.076 | 0.079 |
| Walking the alignment and counting, as `profile` does (`native`) | 3.934 | 1.800 | 2.497 | 0.597 |
| Reference bases from the `MD` tag, as `legacy` (`resolve-htsjdk`) | 1.438 | 1.199 | 0.077 | 0.075 |
| Walking the alignment and counting, as `legacy` does (`dp11`) | 3.594 | 1.810 | 2.156 | 0.611 |

Before, walking an alignment and counting it was two thirds of the time, unpacking a fifth, and decoding a record from its bytes most of the rest. Samples taken with macOS `sample` on a build with symbols showed where in the walk: in the branches on the identity of a base. A base is one of a few letters in no order that a processor can predict, and every column of every read went through several such branches: which symbol it is, whether it is a C or a G for the context, what the base beside it is, which cell it goes to.

## What was changed, one step at a time

Each row is a build of the work at that point, on `HG00096.chrom20`, measured as the work went on; the same build measured twice differs by about 1 %. The files of the builds after steps 1 and 2, after 3 and 4, after 6, and of the final build were compared with those of the build before this change, and were the same.

| Step | `profile`, 1 thread | `profile`, 16 | `legacy`, 1 thread | `legacy`, 16 |
| --- | ---: | ---: | ---: | ---: |
| Before | 3.956 ± 0.013 | 0.340 ± 0.003 | 3.651 ± 0.021 | 0.337 ± 0.005 |
| 1, 2: tables, and only the columns that are counted | 2.077 ± 0.004 | 0.214 ± 0.001 | 2.338 ± 0.003 | 0.331 ± 0.005 |
| 5: the 16-bit counters' rare case out of line | | | 2.249 ± 0.006 | 0.287 ± 0.008 |
| 5: the counting path in line | 2.088 ± 0.004 | 0.214 ± 0.001 | 2.155 ± 0.003 | 0.237 ± 0.002 |
| 3, 4: bases and tags from the bytes, buffers kept | 1.839 ± 0.021 | 0.215 ± 0.000 | 1.953 ± 0.032 | 0.233 ± 0.000 |
| 8: threads divided by the first records | 1.809 ± 0.009 | 0.162 ± 0.000 | 1.933 ± 0.004 | 0.190 ± 0.002 |
| 6: the statistics of `dp-1.1` in strides | | | 1.915 ± 0.006 | 0.173 ± 0.002 |

Step 7 changes nothing measurable for BAM; it is for CRAM (below).

### 1. Tables instead of branches

`Symbol::of` is a table of 256 symbols. The cell of a column in its context, for reference `C` and `G`, is a table by reference symbol and context; a column out of context adds zero to a cell instead of skipping the addition. In the walk of `profile`, a table gives each byte its class (A, C, G, T or none, in either case), one gives the context by the class of a base and of its neighbour, and two give the letter that is reported, as it is and complemented for reverse reads. In the walk of `legacy`, a table gives htsjdk's complement. With the tables alone, a pass that ends with the walk of `profile` (the phase `native`) went from 3.90 to 3.27 s, and one that ends with the walk of `legacy` (`dp11`) from 3.58 to 2.36 s.

### 2. Only the columns that are counted

A tally counts a column only within its window from either end of the read: 25 positions for `profile`, by default, and as many as the Java tool for `legacy`. For a read of 100 bases that is half of its columns, and for a long read almost none. The rest were reported only to be passed over.

`EventSink` has a new method, `window`, which says how far from the ends a sink counts; its default is "everywhere", so no sink has to say anything. Two sinks together ask for the wider of the two. A view walks an operation of the CIGAR string in three parts: the columns near the 5' end and near the 3' end are reported as before, and the middle is only compared, for the edit distance, in a loop without branches that the compiler turns into vector instructions. With this step the two phases went to 2.06 and 1.99 s.

The old walks are kept, unchanged, in [`view/plain.rs`](../../crates/damageprofiler-core/src/view/plain.rs), which is compiled only for the tests. `the_views_report_what_the_plain_ones_report` in `view.rs` gives 60,000 made-up alignments of every kind of CIGAR operation, both strands, lower case, IUPAC codes and with and without flanking bases to both views and to the old walks, and compares every column, the columns near the ends for windows from 0 to 1,000, the read summaries and the counts.

### 3. Bases and tags from the bytes *(yours)*

noodles decodes the bases of a BAM record one at a time through an iterator, and finds a tag by going through every tag with its value. [`source/fields.rs`](../../crates/damageprofiler-core/src/source/fields.rs) turns a byte of packed bases into two letters with a table and walks the tags once, keeping `MD`, `RG` and `NM` and stepping over the others by the sizes of the SAM specification. When the bytes are not what the specification says, nothing is taken from them and noodles reads the record as before, so the error message for a damaged file is the one it was. With step 4, decoding the records of the whole file went from 0.52 to 0.28 s.

This is code that does what the library already does, and it has to follow the specification where the library would. The tests build records through the BAM reader of noodles and compare: every byte of bases, 20,000 lists of tags of every type of which one in three is damaged, and a tag that comes twice. *Yours* because the alternative is to keep the library's slower path, or to propose the faster one to noodles.

### 4. Buffers kept from one record to the next

The record kept its `MD` and `RG` tags as vectors, made anew for every record. With many threads that cost little on its own, but with two threads counting it made a run of four threads take 0.78 to 0.82 s instead of 0.53 s, and with three 0.40 to 0.43 s instead of 0.37 s; the samples showed the time in `malloc` and `free` of the system allocator. Why two counting threads suffer more than three was not found out. Taking the vectors from the record before it is cleared, and filling them again, removed it.

### 5. The counting path in line

`legacy` with sixteen threads gained nothing from steps 1 and 2. Its workers count into 16-bit counters (0003), and the function that adds to one, with its rare case of a counter that is full, was compiled as a call for every column. The rare case is now a function of its own, marked cold, and `Tally::column` and the sinks that forward a column are always compiled in line.

### 6. The statistics of `dp-1.1` in strides

`legacy` reproduces the last digits of the Java tool's mean and standard deviation, which come from adding the length of every read to a floating-point sum, one read at a time (D-19). That loop took a hundredth of a second for every million reads, on one thread, after all others had finished. While a sum stays between two powers of two, the numbers it can take are evenly spaced, and adding the same term moves it by the same whole number of spaces every time, so all additions up to the next power of two are one multiplication. `add_repeatedly` does that and goes through the few additions at each power of two one by one. The result is the loop's to the bit: 200,000 random cases with sums and terms of every size and sign, runs of the lengths of real reads, and the cases without a number. The summary of a billion reads takes 5.3 µs instead of 2.7 s.

### 7. The reference sequence borrowed (CRAM)

For a read without `MD`, a worker takes the bases from the sequence it holds. It took a counted reference to that sequence for every read, and with sixteen threads on one sequence the count was a place that every core wrote to. On the CRAM file, `profile` with sixteen threads took 0.412 ± 0.010 s and 5.77 CPU seconds before this step and 0.289 ± 0.009 s and 3.91 CPU seconds after; `legacy` 0.494 ± 0.009 and 0.346 ± 0.006 s.

## The division of threads *(yours)*

With more than one thread, some unpack BGZF blocks and the others decode and count. 0002 gave a quarter of them to unpacking, from a measurement in which decoding and counting took four times as long as unpacking. Counting now takes less time, and how much less depends on the file: a record of short reads costs about as much to count as one of long reads, but packs into fewer bytes.

For each number of threads, every division was run, with a build that takes the number of unpacking threads from the environment ([spikes/division](../../spikes/division)). `profile`, wall seconds, the fastest in bold:

`HG00096.chrom20`:

| Threads | 1 unpack | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Chosen |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | **1.040** | | | | | | | | 1 |
| 3 | **0.829** | 1.039 | | | | | | | 1 |
| 4 | 0.831 | **0.542** | 1.037 | | | | | | 2 |
| 5 | 0.829 | **0.422** | 0.540 | 1.036 | | | | | 2 |
| 6 | 0.830 | 0.428 | **0.372** | 0.541 | 1.040 | | | | 3 |
| 8 | 0.830 | 0.430 | **0.283** | **0.283** | 0.369 | 0.541 | 1.041 | | 3 |
| 10 | 0.828 | 0.430 | 0.286 | **0.215** | 0.235 | 0.289 | 0.372 | 0.540 | 4 |
| 12 | 0.829 | 0.430 | 0.285 | 0.216 | **0.180** | 0.199 | 0.238 | 0.288 | 5 |
| 14 | 0.829 | 0.431 | 0.286 | 0.219 | 0.174 | **0.168** | 0.174 | 0.199 | 6 |
| 16 | 0.830 | 0.431 | 0.286 | 0.216 | 0.178 | 0.176 | 0.165 | **0.162** | 7 |

JK2134 forty times over:

| Threads | 1 unpack | 2 | 3 | 4 | 5 | 6 | 7 | 8 | Chosen |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | **2.369** | | | | | | | | 1 |
| 3 | **1.221** | 2.370 | | | | | | | 1 |
| 4 | **0.905** | 1.222 | 2.369 | | | | | | 1 |
| 5 | 0.919 | **0.843** | 1.225 | 2.369 | | | | | 1 |
| 6 | 0.936 | **0.638** | 0.858 | 1.222 | 2.371 | | | | 2 |
| 8 | 0.936 | **0.460** | 0.507 | 0.632 | 0.845 | 1.223 | 2.374 | | 2 |
| 10 | 0.935 | 0.467 | **0.367** | 0.425 | 0.503 | 0.631 | 0.845 | 1.223 | 3 |
| 12 | 0.937 | 0.469 | **0.323** | 0.329 | 0.370 | 0.430 | 0.508 | 0.632 | 3 |
| 14 | 0.938 | 0.468 | 0.343 | 0.324 | **0.314** | 0.336 | 0.378 | 0.430 | 4 |
| 16 | 0.938 | 0.469 | 0.342 | 0.334 | 0.330 | 0.322 | **0.314** | 0.330 | 4 |

As long as one side has too few threads, it sets the time, and a thread more for it saves the most: one unpacking thread cannot go below the 0.81 s that unpacking `HG00096.chrom20` takes, and one counting thread not below the 1.04 s of the rest. The best division follows the share of the work that each side is. That share differs between the files: unpacking is 0.45 of a pass over `HG00096.chrom20` with one thread and 0.27 of one over the ancient file, by the phases given below. With the old rule, a quarter of the threads from eight on and one below, `HG00096.chrom20` would take 0.831 s on four threads instead of 0.542, 0.830 s on six instead of 0.372, and 0.216 s on sixteen instead of 0.162.

The estimate: unpacking costs by the packed byte, decoding and counting by the read and a little by the base. On this machine, from the phases of both files: unpacking took 0.811 s for the 314 MB of packed records of `HG00096.chrom20` (2.6 ns a byte) and 0.874 s for the 367 MB of the ancient file (2.4 ns); the rest of a pass of `profile` took 337 ns for a read of 100 bases and 292 ns for one of 51. The constants in the code, 2.4 ns for a packed byte, 215 ns for a read and 1.35 ns for a base, were fitted to an earlier build of this work, and give shares of 0.423 and 0.274 where the phases of the final build give 0.45 and 0.27. So the share of unpacking in the work is

```
2.4 · packed bytes / (2.4 · packed bytes + 215 + 1.35 · bases)
```

per record, which is 0.423 for `HG00096.chrom20`, 0.274 for JK2134 and 0.297 for JK2067, as `phases <BAM> sizes` prints them. `RecordSizes::at_the_start_of` reads the first megabyte of records of a BAM file before the run, and the threads are divided in that proportion, to the nearest thread, at least one of each kind. The files are opened a second time for this, and read at named places, so that a stream given by a name, such as `/dev/stdin`, is not read from at all; it, and standard input, get a third, which lies between the two shares that were measured. SAM text and CRAM have all threads counting, as before.

The constants are from one machine and two files. Only their proportions matter, and a machine on which unpacking is faster or slower than counting by another factor would want other ones; `phases <BAM> sizes` prints what the estimate is for a file, and the patch in `spikes/division` gives the sweep. This is *yours* because the alternative, a fixed share, is simpler. But no fixed share is right for both files: a third makes `HG00096.chrom20` on four threads 53 % slower than it can be (one unpacking thread where two are best) and on ten threads 33 % slower, and 0.4 makes the ancient file on four threads 35 % slower. The division from the first records is the fastest one in 16 of the 20 cases above, and in the other four at most 9 % slower (the ancient file on five threads).

## Result

`HG00096.chrom20`, BAM:

| Threads | `profile` before | after | Faster | `legacy` before | after | Faster | Peak memory after, `profile` / `legacy` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 3.974 ± 0.012 | 1.850 ± 0.019 | 2.1× | 3.675 ± 0.017 | 1.947 ± 0.011 | 1.9× | 5.0 / 5.4 MB |
| 2 | 3.150 ± 0.017 | 1.033 ± 0.003 | 3.0× | 2.860 ± 0.006 | 1.118 ± 0.002 | 2.6× | 8.8 / 9.4 MB |
| 3 | 1.807 ± 0.008 | 0.829 ± 0.002 | 2.2× | 1.668 ± 0.005 | 0.834 ± 0.002 | 2.0× | 8.9 / 11.3 MB |
| 4 | 1.263 ± 0.005 | 0.535 ± 0.001 | 2.4× | 1.185 ± 0.003 | 0.589 ± 0.004 | 2.0× | 11.7 / 12.6 MB |
| 6 | 0.826 ± 0.001 | 0.368 ± 0.003 | 2.2× | 0.846 ± 0.001 | 0.409 ± 0.005 | 2.1× | 14.5 / 16.0 MB |
| 8 | 0.572 ± 0.006 | 0.284 ± 0.001 | 2.0× | 0.566 ± 0.016 | 0.285 ± 0.000 | 2.0× | 15.7 / 20.2 MB |
| 12 | 0.418 ± 0.020 | 0.178 ± 0.001 | 2.3× | 0.391 ± 0.005 | 0.199 ± 0.007 | 2.0× | 22.2 / 26.9 MB |
| 16 | 0.341 ± 0.008 | 0.163 ± 0.002 | 2.1× | 0.343 ± 0.007 | 0.175 ± 0.002 | 2.0× | 27.4 / 31.5 MB |

JK2134 forty times over, BAM:

| Threads | `profile` before | after | Faster | `legacy` before | after | Faster |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 5.778 ± 0.020 | 3.341 ± 0.013 | 1.7× | 5.227 ± 0.022 | 3.062 ± 0.020 | 1.7× |
| 2 | 4.843 ± 0.036 | 2.373 ± 0.001 | 2.0× | 4.289 ± 0.011 | 2.103 ± 0.003 | 2.0× |
| 4 | 2.310 ± 0.012 | 0.905 ± 0.003 | 2.6× | 2.145 ± 0.019 | 0.922 ± 0.001 | 2.3× |
| 8 | 0.868 ± 0.019 | 0.461 ± 0.004 | 1.9× | 0.834 ± 0.012 | 0.468 ± 0.001 | 1.8× |
| 12 | 0.601 ± 0.027 | 0.324 ± 0.007 | 1.9× | 0.616 ± 0.026 | 0.340 ± 0.002 | 1.8× |
| 16 | 0.495 ± 0.026 | 0.340 ± 0.001 | 1.5× | 0.519 ± 0.020 | 0.348 ± 0.002 | 1.5× |

`HG00096.chrom20`, CRAM 3.1 with `-r`:

| Threads | `profile` before | after | Faster | `legacy` before | after | Faster | Peak memory after, `profile` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4.456 ± 0.012 | 2.542 ± 0.006 | 1.8× | 4.639 ± 0.029 | 3.074 ± 0.010 | 1.5× | 165 MB |
| 4 | 1.362 ± 0.123 | 0.727 ± 0.056 | 1.9× | 1.365 ± 0.047 | 0.947 ± 0.051 | 1.4× | 258 MB |
| 8 | 0.720 ± 0.009 | 0.420 ± 0.007 | 1.7× | 0.807 ± 0.015 | 0.500 ± 0.006 | 1.6× | 313 MB |
| 16 | 0.499 ± 0.006 | 0.289 ± 0.007 | 1.7× | 0.574 ± 0.007 | 0.347 ± 0.002 | 1.7× | 510 MB |

- **Half the instructions.** A pass of `profile` over `HG00096.chrom20` takes 26.2 billion instructions where it took 64.9 billion, and with sixteen threads 2.44 CPU seconds where it took 5.29.
- **Memory is about as it was.** The figures before were 5.0 MB on one thread and 30.8 MB on sixteen for `profile`, and 165 and 492 MB for CRAM.
- **Two threads now gain**: one unpacks and one counts, and the two parts are about equally large.
- **The ancient file stops gaining at twelve threads**, where the thread that reads the file and hands out the records is the limit (below).
- **`legacy` on CRAM gains less.** Without `MD` tags it first writes the tag from the reference and then reads the bases back from it, as htsjdk does (`md/MD from reference` below), and that was not touched.

## Micro-benchmarks *(yours)*

`cargo bench -p damageprofiler-benches` measures the parts on their own, on made-up reads and a fixture, so that a change to one of them can be judged without a large file: walking and counting reads of 50, 100 and 5,000 bases for both commands, and of 100 bases with insertions and deletions for `profile`; the reference bases from an `MD` tag and the tag from the reference; decoding the 1,496 BAM records of `tests/fixtures/regions/reads.bam`; and the summary statistics of `legacy` for a billion reads. They are not run in CI, whose machines differ from run to run. Criterion is a dependency of that crate alone, as a development dependency, so neither the library nor the program depends on it.

The same benchmarks on the code before this change (`--warm-up-time 1 --measurement-time 3`):

| Benchmark | Before | After |
| --- | ---: | ---: |
| `walk/profile, 50 bases` | 953.5 µs | 358.9 µs |
| `walk/legacy, 50 bases` | 822.9 µs | 192.8 µs |
| `walk/profile, 100 bases` | 866.3 µs | 164.5 µs |
| `walk/legacy, 100 bases` | 800.4 µs | 188.1 µs |
| `walk/profile, 100 bases with indels` | 947.4 µs | 193.2 µs |
| `walk/profile, 5000 bases` | 841.6 µs | 9.7 µs |
| `walk/legacy, 5000 bases` | 535.0 µs | 13.3 µs |
| `md/reference from MD, 100 bases` | 31.9 µs | 31.9 µs |
| `md/MD from reference, 100 bases` | 180.3 µs | 177.2 µs |
| `decode/BAM records` | 130.4 µs | 62.2 µs |
| `statistics/legacy summary, 10^9 reads` | 2.711 s | 5.3 µs |

Each `walk` benchmark walks 100,000 bases. `profile` counts 25 positions from either end, so a read of 50 bases has all its columns reported still, one of 100 bases half of them, and one of 5,000 bases 50.

## Consequences

- **A sink that counts only near the ends should say so** with `window`, or every column is reported to it. One that does not say anything gets every column, as before.
- **The views have two places that decide which columns there are**: the reported ends and the compared middle. The comparison with the old walks is what holds them together; a change to a view should keep that test passing and not change the old walks.
- **A change to how BAM records are decoded** has to keep `source/fields.rs` within the specification, or leave the record to noodles.
- **Opening a BAM file with several threads reads its first megabyte twice.** Looking at it takes 2 to 4 ms on these files.
- **The division of threads is no longer the same for every file**, which changes nothing in the output; the tests of 0002 run every fixture with 1, 2, 3 and 16 threads.

## Not done, not measured

- **The reading thread is the limit from about twelve threads on short reads.** It copies each record into a batch, about 26 million records a second, and on the ancient file sixteen threads are no faster than twelve. Batches that are one buffer of bytes, cut where records end, would lift that; it is a larger change to the pool and is left for later.
- **One pool for unpacking and counting**, in which a thread does whichever work is waiting, would make the division unnecessary.
- **Other allocators** were not tried; after step 4 `malloc` and `free` are a small share of the samples.
- **Linux and x86_64**, and machines with other numbers of cores. M2-08 builds for aarch64; the plan's benchmark of M7 runs on Linux.
- **Long reads**, where unpacking is most of the work, and **SAM text**.
- **Standard input** gets a third, whatever it holds.
- **Two threads** are always one that unpacks and one that counts, and the larger of the two parts sets the time.

## Reproduce

Needs hyperfine 2, the datasets (`cargo xtask data fetch hg00096-chr20 jk2134-ena`), and for CRAM the files of `spikes/io-library/prepare.sh`. From the repository root:

```sh
HG=data/cache/datasets/hg00096-chr20/HG00096.chrom20.bam
samtools cat -o /tmp/x40.bam $(for i in $(seq 40); do echo data/cache/datasets/jk2134-ena/JK2134.MT_realigned.rmdup.bam; done)

# Where the time goes, and what the first records say
cargo build --release -p damageprofiler-core --example phases
for phase in inflate raw record resolve-native resolve-htsjdk native dp11 sizes; do
    target/release/examples/phases $HG $phase
done

# Result
cargo build --release
for threads in 1 2 3 4 6 8 12 16; do
    hyperfine --shell=none --warmup 1 --runs 5 \
        "target/release/damageprofiler-rs profile -i $HG -o /tmp/out --threads $threads"
done

# The division: every number of unpacking threads
git apply spikes/division/unpackers-from-the-environment.patch
cargo build --release
for unpackers in 1 2 3 4 5 6 7; do
    hyperfine --shell=none --warmup 1 --runs 5 \
        "env DPRS_UNPACKERS=$unpackers target/release/damageprofiler-rs profile -i $HG -o /tmp/out --threads 8"
done
git apply -R spikes/division/unpackers-from-the-environment.patch

# The parts on their own
cargo bench -p damageprofiler-benches
```
