# 0004: A share of the reads is chosen by their names; a number of reads is a stop, and the same stop for any number of threads

| | |
| --- | --- |
| Status | Accepted on 2026-12-19 |
| Issue | M2-04 |
| Question | [PLAN.md](../../PLAN.md), section 4: "Read cap and seeded subsampling", with mapDamage's `-n` as the tool it is held against, and section 5: `--max-reads`, `--subsample <FRACTION>`, `--seed` |
| Code | [`damageprofiler_core::sampling`](../../crates/damageprofiler-core/src/sampling.rs), [`pool::run_up_to`](../../crates/damageprofiler-core/src/pool.rs) |
| Evidence | The tables below; [`tests/fewer_reads.rs`](../../crates/damageprofiler-core/tests/fewer_reads.rs) |

## Decision

- **`--subsample FRACTION` chooses by name.** A record belongs to the share if SipHash-2-4 of its read name, under the key (seed, 0), has upper 53 bits below the fraction times 2^53. Nothing else enters into it.
- **`--seed` is 0 unless given.** The same command gives the same output; no run depends on the clock.
- **`--max-reads N` is a stop.** Counting ends with the read that makes `N` counted reads, and the input is not read beyond it. The output is that of an input which ends there, for any number of threads.
- **Both together** count the first `N` reads of the share.
- **`legacy` has neither.** It has the command line of DamageProfiler 1.1.

Two of these are choices between things that would both work, and they are yours to overrule: by name or by place (next section), and a stop or a random choice of `N` (the section after it).

## Setting

Apple M3 Max, 16 cores, macOS 27.2.1, rustc 1.100.1, hyperfine 2.0.0, five runs each after one warm-up. The input is HG00096 chromosome 20 of the 1000 Genomes Project (`hg00096-chr20` in `data/datasets.toml`): a BAM file of 318 MB with 2,931,500 records, 2,921,259 of them paired, under 1,473,088 read names.

## The share: by name, not by place

There are two ways to choose a share that is the same in every run.

1. *By place.* A stream of random numbers from a seed, and the record at place `i` of the input gets the `i`th number. This is what the plan had in mind when it named `rand_chacha` for subsampling, and it is what `mapDamage -n 0.1` does with Python's generator.
2. *By name.* A hash of the read name under the seed. This is what `samtools view --subsample` does.

By place, which reads are chosen depends on where they stand. The same reads sorted another way give another choice, and so does the same file once region restriction (M2-06) reads only part of it through an index: with an index a read would have another place than without. The workers would also need the place of every record. By name there is nothing to keep in step: the choice is the same for any number of threads because it does not know about threads, and the same from SAM, BAM and later CRAM because the name is the same.

By name, the two reads of a pair go together, and so do the secondary and supplementary alignments of a read. For counting damage that is not needed today, since every record is counted on its own, but it is what a user of samtools expects, and M4-07 (unmerged pairs) will count pairs.

What by name costs:

- **The name stands for the read.** Records without a name (`*`) are all chosen or all left out. Reads of different libraries with the same name share their fate; that does not bias anything, but the draws are then not independent.
- **The share is not exact.** Every name is a draw. On the test file, `--subsample 0.5` kept 1,467,957 of 2,931,500 records and `0.1` kept 293,066.

**Why SipHash-2-4.** Read names are highly regular: flow cell, lane, tile, coordinates, or an accession and a running number. A hash that is only fast would let that show in the choice. SipHash is built to give, under a key, values that cannot be told from random ones, the seed is its key, and its values are published, so the implementation can be checked: the five values in the unit test are from the paper and from the list that comes with the reference implementation. It is about 40 lines of own code instead of a dependency.

**Is the share fair on real names?** The 1,473,088 names of the test file, each fraction with many seeds, in a one-off check that is not part of the tests. For every seed, the number of names kept was turned into its distance from the expected number in standard deviations of a binomial count. For a fair choice these distances have mean 0 and mean square 1.

| Fraction | Seeds | Mean distance | Mean square | Largest |
| --- | --- | --- | --- | --- |
| 0.5 | 0 to 399 | 0.100 ± 0.050 | 1.04 | 2.9 |
| 0.1 | 0 to 399 | 0.016 ± 0.050 | 0.94 | 2.6 |
| 0.01 | 0 to 399 | 0.001 ± 0.050 | 1.12 | 3.1 |
| 0.5 | 1,000,000 to 1,001,999 | −0.007 ± 0.022 | 0.99 | 3.7 |
| 0.25 | 1,000,000 to 1,001,999 | −0.003 ± 0.022 | 1.00 | 3.4 |

The first row is two standard errors from 0, which is why the fourth was run: with five times as many seeds nothing is left of it.

**53 bits** because a `f64` holds whole numbers up to 2^53 exactly: the fraction times 2^53 is computed without rounding, so the comparison is the same on every platform.

## The number: a stop, not a random choice

`mapDamage -n N` with `N` of 1 or more chooses `N` reads at random from the whole file. It does that by reservoir sampling: it holds `N` reads in a list and reads the file to its end (read in the source of the pinned container, [docs/research/reference-tools.md](../research/reference-tools.md)). nf-core/eager passes `-n N --downsample-seed=1` to it.

`--max-reads N` here does something else: it counts the first `N` reads and stops reading. Reasons:

- **Time.** A random choice of `N` has to see every record. A stop sees only the beginning; see the table below. The requests behind this (nf-core/eager #1020 and #1022) were for a cap on the reads.
- **Memory.** Counters cannot give a read back, so a random choice of exactly `N` reads needs the `N` reads themselves until the end, or two passes over the input, which standard input does not allow. Memory that does not grow with what the user asks for is a rule of this tool (M2-02).
- **`--subsample` covers the random choice** when the number of reads is roughly known: a tenth of them instead of exactly 100,000.

What a stop costs: the first reads of a file sorted by coordinate are those at the start of the first reference sequences. For the damage pattern of one genome that is rarely a concern; for `--by reference` on a file with many reference sequences it is the wrong tool, and the documentation says so.

*If you want `--max-reads` to mean what `mapDamage -n N` means, or want that as a third option, it can be built: the `N` records whose names hash lowest are a random choice of `N` that does not depend on threads or order. They would be held as raw records until the end of the input and counted then, at about 200 bytes per read of this kind.*

## How the stop is the same for any number of threads

Only the worker that decoded a record knows whether it was counted: reads are left out for a flag, skipped for want of reference bases, or outside the share. So the reading thread cannot count to `N` itself, and workers that are let loose would count past it.

The reading thread therefore hands out no more records than could all be counted without passing `N`: `N`, less what was counted in the batches that have come back, less the records in the batches still out. When that is nothing, it waits for a batch to come back. The run ends when `N` is reached and nothing is out.

Every record that was handed out is counted or looked at, and what was handed out is a beginning of the input. It ends exactly with the read that made `N`: at the moment the last batch was handed out, `N` could only be reached in the end if every record that was out then was counted, the last one too. So whichever way the batches fell, the run has seen the records up to that read and no other, and every number in the output, also the reads left out and skipped, is that of an input which ends there.

`tests/fewer_reads.rs` checks this against files that end there: twelve values of `N`, SAM and BAM, 1, 2, 3 and 16 threads, batches of 1 to 512 records, with and without groups. The pool has tests of its own for where the run ends and which errors are still found.

Towards the end of such a run fewer batches are out at a time, and the last stretch runs one small batch after the other. The stretch is the longer the more records are passed over per counted read.

## Measurements

`profile` on the test file. "Before" is the commit of M2-03.

| Run | 1 thread | 16 threads | Records read | Reads counted |
| --- | --- | --- | --- | --- |
| Before, all reads | 3.909 ± 0.017 s | 0.345 ± 0.011 s | 2,931,500 | 2,885,340 |
| All reads | 3.975 ± 0.015 s | 0.344 ± 0.011 s | 2,931,500 | 2,885,340 |
| `--subsample 0.5` | 2.538 ± 0.002 s | 0.223 ± 0.005 s | 2,931,500 | 1,445,023 |
| `--subsample 0.1` | 1.233 ± 0.007 s | 0.215 ± 0.001 s | 2,931,500 | 288,554 |
| `--subsample 0.01` | 0.928 ± 0.007 s | 0.215 ± 0.001 s | 2,931,500 | 28,825 |
| `--max-reads 1000000` | 1.377 ± 0.009 s | 0.123 ± 0.005 s | 1,016,418 | 1,000,000 |
| `--max-reads 100000` | 0.141 ± 0.001 s | 0.018 ± 0.000 s | 101,524 | 100,000 |
| `--subsample 0.1 --max-reads 100000` | 0.424 ± 0.002 s | 0.079 ± 0.000 s | 1,015,735 | 100,000 |

- **A share saves decoding and counting, not reading.** A record outside the share is not decoded: its name is looked at where it lies. What is left at a small fraction is unpacking the file and hashing every name, 0.93 s on one thread. With sixteen threads the one reading thread sets the pace, and a share below a half gains nothing more.
- **A stop saves everything behind it.**
- **A run without either is 1.7 % slower on one thread** (1.3 and 2.1 % in a second comparison of eight runs each) **and unchanged with sixteen.** The number of instructions is the same, 64.6 thousand million; the processor needs more cycles for them. Nothing was done about it; M2-07 is the issue for it.

Peak memory is unchanged: 4.6 MB on one thread, 30 MB with sixteen, and less with a share or a stop.

## Consequences

- The summary file records `settings.subsample`, `settings.seed` and `settings.max_reads`, and under `reads` the records outside the share (`not_sampled`) and whether the run stopped at the number (`stopped_at_max_reads`). `reads.records` is what was read, not what the file holds, when the run stopped.
- A record outside the share is not decoded, so an error in it is not found, and a record behind the stop is not read at all. Which errors a run reports therefore depends on these options, though not on threads.
- When a run stops at the number and the input is standard input, the warning that the input looks cut off is not given. The end of the stream was not read, or only by a thread that had read ahead, and which of the two is a matter of timing. For a file the end is looked up, as before.
- `rand_chacha` stays in the plan for the MCMC of M5. Subsampling does not use it.
- A `Counter` can be asked whether it wants a record before the record is decoded. Read filters that need only the fixed fields of a record (M4-01) could use the same place.

## Not measured

- Linux and x86_64.
- The time of the hash by itself.
- A stop in a file where most records are passed over, which is where the last stretch is long.
- Read names of other sequencers and archives than those of the test file (`SRR062634.4310012`); the unit tests use names in the layout of Illumina instruments.
- Agreement with `mapDamage -n`. Its choice comes from Python's generator and from the place of a read, so the reads would differ by design; what could be compared is the damage pattern of two random shares, which says little.

## Reproduce

```sh
cargo build --release
input=data/cache/datasets/hg00096-chr20/HG00096.chrom20.bam   # cargo xtask data fetch hg00096-chr20
for threads in 1 16; do
  hyperfine --warmup 1 --runs 5 \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads" \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads --subsample 0.5" \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads --subsample 0.1" \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads --subsample 0.01" \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads --max-reads 1000000" \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads --max-reads 100000" \
    "target/release/damageprofiler-rs profile -i $input -o out -@ $threads --subsample 0.1 --max-reads 100000"
done
cargo test -p damageprofiler-core --test fewer_reads
```

The check of the share on real names counted, for each seed, the names of `samtools view $input | cut -f1 | sort -u` that `Subsample::keeps`.
