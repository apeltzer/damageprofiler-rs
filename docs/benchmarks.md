# Benchmarks

How fast `damageprofiler-rs` is, and how much memory it takes, next to the original tools doing the same job on the same files.

All times come from one machine, an Apple M3 Max with macOS. Nothing was timed on Linux. The tables and charts on this page are made from [benchmarks/results](../benchmarks/results) by `cargo xtask bench report`, and a test fails if the two do not match.

## Summary

- **DamageProfiler 1.1**: `legacy` writes the same files, byte for byte, in an eighth to a sixtieth of the time. It needs 6 to 7 MiB of memory, where DamageProfiler takes up to 5.0 GiB with 16 GB allowed. With the 1 GB that its start script gives it, it runs out of memory on the file of 1 million reads.
- **mapDamage 2.2.3**: `profile` writes the same tables 6.8 to 138 times faster, `fit` estimates the damage model 35 and 82 times faster, and `rescale` gives the same qualities 10 to 77 times faster. With a large reference, commands with `-r` need more memory than mapDamage: 464 MiB against 218 MiB on the human genome, 1.1 GiB against 208 MiB on barley.
- **PMDtools 0.60**: 45 to 198 times faster, for the damage table and for filtering reads by score.
- **The newer tools in C++ and Rust** (metaDMG, bam2prof, pmdshodh, ngsBriggs, pmd-mask, bamUtil) are much closer: 1.1 to 3.8 times, apart from ngsBriggs on the smallest file.

Against DamageProfiler and mapDamage, the largest factors come from the small files, on which both spend most of their time starting up. On 1 million reads of a human genome they are 13 and 11.

![Wall time of the damage profile on 1 million reads, by command](images/benchmarks/t1-motala12-1m-time.svg)

![Peak memory of the damage profile on 1 million reads, by command](images/benchmarks/t1-motala12-1m-memory.svg)

<!-- summary -->

| Task | Against | Inputs | Faster by | Memory of the original | Our memory |
| --- | --- | ---: | ---: | ---: | ---: |
| T1 | DamageProfiler 1.1 (`t1-damageprofiler`) | 6 | 8.4× to 60× | 4.6 GiB | 6.6 MiB |
| T1 | DamageProfiler 0.4.9 (`t1-damageprofiler-0.4.9`) | 6 | 10× to 114× | 4.7 GiB | 6.6 MiB |
| T1 | mapDamage 2.2.3 (`t1-mapdamage`) | 6 | 6.8× to 102× | 218 MiB | 1.1 GiB |
| T1 | PMDtools 0.60 (`t1-pmdtools`) | 6 | 73× to 198× | 14 MiB | 6.5 MiB |
| T1 | bam2prof 1.1.3 (`t1-bam2prof`) | 6 | 1.6× to 3.5× | 12 MiB | 6.4 MiB |
| T1 | pmdshodh 0.4.2 (`t1-pmdshodh`) | 6 | 1.9× to 3.0× | 22 MiB | 6.4 MiB |
| T1 | metaDMG-cpp 0.5.4 (`t1-metadmg`) | 6 | 1.5× to 2.0× | 22 MiB | 6.4 MiB |
| T2 | DamageProfiler 1.1 (`t2-damageprofiler`) | 4 | 14× to 61× | 5.0 GiB | 6.7 MiB |
| T2 | DamageProfiler 1.1 (`t2-damageprofiler-default-heap`) | 3 | 49× to 61× | 435 MiB | 6.7 MiB |
| T2 | mapDamage 2.2.3 (`t2-mapdamage`) | 4 | 11× to 138× | 216 MiB | 464 MiB |
| T3 | DamageProfiler 1.1 (`t3-damageprofiler`) | 1 | 14× | 974 MiB | 7.7 MiB |
| T3 | mapDamage 2.2.3 (`t3-mapdamage`) | 1 | 30× | 207 MiB | 21 MiB |
| T3 | bam2prof 1.1.3 (`t3-bam2prof`) | 1 | 1.5× | 14 MiB | 21 MiB |
| T3 | metaDMG-cpp 0.5.4 (`t3-metadmg`) | 1 | 1.2× | 18 MiB | 21 MiB |
| T3 | PyDamage 1.0 (`t3-pydamage`) | 1 | 26× | 1.2 GiB | 7.3 MiB |
| T4 | mapDamage 2.2.3 (`t4-mapdamage`) | 2 | 35× to 82× | 806 MiB | 450 MiB |
| T4 | ngsBriggs 0.2.0 (`t4-ngsbriggs`) | 2 | 2.5× to 13× | 4.0 MiB | 6.3 MiB |
| T4 | metaDMG-cpp 0.5.4 (`t4-metadmg`) | 2 | 2.0× to 2.0× | 21 MiB | 6.3 MiB |
| T4 | PyDamage 1.0 (`t4-pydamage`) | 2 | 18× to 38× | 333 MiB | 6.3 MiB |
| T5 | mapDamage 2.2.3 (`t5-mapdamage`) | 2 | 23× to 77× | 818 MiB | 451 MiB |
| T5 | mapDamage 2.2.3 (`t5-mapdamage-rescale-only`) | 2 | 10× to 63× | 213 MiB | 451 MiB |
| T6 | pmdshodh 0.4.2 (`t6-pmdshodh`) | 3 | 1.4× to 1.6× | 19 MiB | 6.1 MiB |
| T6 | PMDtools 0.60 (`t6-pmdtools`) | 3 | 46× to 67× | 14 MiB | 6.2 MiB |
| T6 | PMDtools 0.60 (`t6-pmdtools-eager`) | 3 | 45× to 65× | 783 MiB | 6.3 MiB |
| T6 | metaDMG-cpp 0.5.4 (`t6-metadmg`) | 3 | 1.6× to 1.7× | 5.3 MiB | 5.4 MiB |
| T7 | bamUtil 1.0.15 (`t7-bamutil`) | 3 | 2.4× to 3.8× | 7.0 MiB | 6.2 MiB |
| T7 | pmd-mask 0.3.2 (`t7-pmd-mask`) | 3 | 1.1× to 1.3× | 6.8 MiB | 452 MiB |

<!-- end -->

"Faster by" is the wall time of the original divided by ours, with one thread each, from the slowest to the fastest input. Time a tool needs to prepare its input is not in it; the tables below give both.

## How to read the figures

- **A time is shown only if the outputs agree.** Every original is compared with its counterpart after it was timed. [What was compared](#what-was-compared) lists each comparison and the difference it may have.
- **One thread each.** The originals have one, apart from Java, which uses more than one core for itself. Processor time shows this.
- **Wall time is the median** of five runs with a warm page cache. Commands of 2 to 5 minutes ran three times, longer ones once. A run would have been stopped after 30 minutes; none was.
- **Peak memory** is that of the largest process of a command.
- **Preparation** is what a tool needs first, such as reads grouped by name or an index. The tables give the factor without and with it.
- **The files are small**, 15,000 to 3 million reads for the tasks, so that the slowest tools finish. [More reads](#more-reads) goes up to 10 million.
- **DamageProfiler has 16 GB of memory** for Java where nothing else is said. Its start script from Bioconda gives it 1 GB, which is timed as `t2-damageprofiler-default-heap`.

## The machine

<!-- machine -->

| | |
| --- | --- |
| Machine | Mac15,9, Apple M3 Max |
| Cores | 12 performance, 4 efficiency |
| Memory | 64 GiB |
| Storage | APPLE SSD AP2048Z |
| System | macOS 27.3, Darwin 27.3.0 |
| Timed with | hyperfine 2.0.0 |
| Our program built with | rustc 1.100.1 (20ddd0171 2026-11-25), release build |

<!-- end -->

## Tasks

<!-- tasks -->

### T1: Damage profile, tables only

#### `tu7`, 21,321 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 21 ms | 21 ms to 21 ms | 19 ms | 6.1 MiB |  |  |  |
| `t1-damageprofiler` | DamageProfiler 1.1 | 1.26 s | 1.26 s to 1.28 s | 2.36 s | 294 MiB |  | 60× |  |
| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | 2.37 s | 2.35 s to 2.40 s | 2.38 s | 435 MiB |  | 114× |  |
| `t1-profile-mapdamage` | damageprofiler-rs | 24 ms | 23 ms to 27 ms | 21 ms | 6.2 MiB |  |  |  |
| `t1-mapdamage` | mapDamage 2.2.3 | 2.41 s | 2.38 s to 2.45 s | 2.32 s | 213 MiB |  | 102× |  |
| `t1-profile-pmdtools` | damageprofiler-rs | 21 ms | 20 ms to 22 ms | 19 ms | 5.9 MiB |  |  |  |
| `t1-pmdtools` | PMDtools 0.60 | 1.52 s | 1.51 s to 1.54 s | 1.53 s | 14 MiB |  | 73× |  |
| `t1-profile` | damageprofiler-rs | 16 ms | 15 ms to 17 ms | 14 ms | 5.8 MiB |  |  |  |
| `t1-bam2prof` | bam2prof 1.1.3 | 49 ms | 49 ms to 51 ms | 43 ms | 12 MiB |  | 3.1× |  |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 29 ms | 29 ms to 44 ms | 27 ms | 8.3 MiB |  | 1.9× |  |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 28 ms | 28 ms to 29 ms | 26 ms | 5.9 MiB | 48 ms | 1.8× | 4.9× |

What could not be matched:

- `t1-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler-0.4.9`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: runs on Java 8, for which it was released.
- `t1-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t1-pmdshodh`: also scores every read, for its histogram of scores.
- `t1-metadmg`: needs the reads grouped by name.


#### `jk2134`, 30,067 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 27 ms | 27 ms to 28 ms | 25 ms | 6.3 MiB |  |  |  |
| `t1-damageprofiler` | DamageProfiler 1.1 | 1.38 s | 1.37 s to 1.40 s | 2.03 s | 326 MiB |  | 50× |  |
| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | 2.44 s | 2.43 s to 2.44 s | 4.29 s | 574 MiB |  | 89× |  |
| `t1-profile-mapdamage` | damageprofiler-rs | 32 ms | 31 ms to 32 ms | 29 ms | 6.3 MiB |  |  |  |
| `t1-mapdamage` | mapDamage 2.2.3 | 2.73 s | 2.71 s to 2.75 s | 2.64 s | 212 MiB |  | 87× |  |
| `t1-profile-pmdtools` | damageprofiler-rs | 27 ms | 26 ms to 27 ms | 24 ms | 6.0 MiB |  |  |  |
| `t1-pmdtools` | PMDtools 0.60 | 3.38 s | 3.35 s to 3.39 s | 3.40 s | 14 MiB |  | 128× |  |
| `t1-profile` | damageprofiler-rs | 20 ms | 20 ms to 21 ms | 18 ms | 6.0 MiB |  |  |  |
| `t1-bam2prof` | bam2prof 1.1.3 | 62 ms | 62 ms to 64 ms | 57 ms | 12 MiB |  | 3.1× |  |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 43 ms | 42 ms to 45 ms | 41 ms | 8.8 MiB |  | 2.1× |  |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 41 ms | 40 ms to 42 ms | 39 ms | 6.0 MiB | 76 ms | 2.0× | 5.8× |

What could not be matched:

- `t1-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler-0.4.9`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: runs on Java 8, for which it was released.
- `t1-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t1-pmdshodh`: also scores every read, for its histogram of scores.
- `t1-metadmg`: needs the reads grouped by name.


#### `jorgen533`, 15,438 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 22 ms | 22 ms to 23 ms | 21 ms | 6.6 MiB |  |  |  |
| `t1-damageprofiler` | DamageProfiler 1.1 | 1.33 s | 1.32 s to 1.34 s | 4.08 s | 362 MiB |  | 60× |  |
| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | 2.38 s | 2.37 s to 2.41 s | 3.65 s | 469 MiB |  | 106× |  |
| `t1-profile-mapdamage` | damageprofiler-rs | 24 ms | 24 ms to 26 ms | 21 ms | 10 MiB |  |  |  |
| `t1-mapdamage` | mapDamage 2.2.3 | 2.32 s | 2.32 s to 2.34 s | 2.23 s | 211 MiB |  | 98× |  |
| `t1-profile-pmdtools` | damageprofiler-rs | 19 ms | 19 ms to 20 ms | 17 ms | 6.2 MiB |  |  |  |
| `t1-pmdtools` | PMDtools 0.60 | 2.32 s | 2.30 s to 2.34 s | 2.33 s | 13 MiB |  | 121× |  |
| `t1-profile` | damageprofiler-rs | 15 ms | 14 ms to 16 ms | 13 ms | 6.0 MiB |  |  |  |
| `t1-bam2prof` | bam2prof 1.1.3 | 51 ms | 49 ms to 54 ms | 44 ms | 12 MiB |  | 3.5× |  |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 31 ms | 31 ms to 31 ms | 29 ms | 8.5 MiB |  | 2.1× |  |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 26 ms | 26 ms to 27 ms | 24 ms | 5.9 MiB | 48 ms | 1.8× | 5.1× |

What could not be matched:

- `t1-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler-0.4.9`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: runs on Java 8, for which it was released.
- `t1-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t1-pmdshodh`: also scores every read, for its histogram of scores.
- `t1-metadmg`: needs the reads grouped by name.


#### `motala12-1m`, 1,000,660 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 493 ms | 491 ms to 498 ms | 491 ms | 6.5 MiB |  |  |  |
| `t1-damageprofiler` | DamageProfiler 1.1 | 6.56 s | 6.51 s to 6.57 s | 11.0 s | 3.8 GiB |  | 13× |  |
| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | 7.42 s | 7.34 s to 7.65 s | 9.20 s | 1.6 GiB |  | 15× |  |
| `t1-profile-mapdamage` | damageprofiler-rs | 2.63 s | 2.62 s to 2.63 s | 2.62 s | 464 MiB |  |  |  |
| `t1-mapdamage` | mapDamage 2.2.3 | 27.6 s | 27.2 s to 28.6 s | 27.5 s | 218 MiB |  | 11× |  |
| `t1-profile-pmdtools` | damageprofiler-rs | 660 ms | 653 ms to 666 ms | 658 ms | 6.4 MiB |  |  |  |
| `t1-pmdtools` | PMDtools 0.60 | 2.1 min | 2.1 min to 2.2 min | 2.2 min | 14 MiB |  | 195× |  |
| `t1-profile` | damageprofiler-rs | 510 ms | 508 ms to 512 ms | 509 ms | 6.3 MiB |  |  |  |
| `t1-bam2prof` | bam2prof 1.1.3 | 1.15 s | 1.14 s to 1.16 s | 1.14 s | 12 MiB |  | 2.3× |  |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 1.51 s | 1.48 s to 1.54 s | 1.50 s | 17 MiB |  | 3.0× |  |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 973 ms | 965 ms to 983 ms | 970 ms | 21 MiB | 2.21 s | 1.9× | 6.2× |

What could not be matched:

- `t1-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler-0.4.9`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: runs on Java 8, for which it was released.
- `t1-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t1-pmdshodh`: also scores every read, for its histogram of scores.
- `t1-metadmg`: needs the reads grouped by name.


#### `hg00096-chr20`, 2,924,253 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 1.91 s | 1.90 s to 1.92 s | 1.90 s | 6.2 MiB |  |  |  |
| `t1-damageprofiler` | DamageProfiler 1.1 | 16.1 s | 15.9 s to 16.2 s | 20.7 s | 2.2 GiB |  | 8.4× |  |
| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | 19.9 s | 18.3 s to 20.0 s | 22.7 s | 4.7 GiB |  | 10× |  |
| `t1-profile-mapdamage` | damageprofiler-rs | 2.76 s | 2.76 s to 2.78 s | 2.76 s | 68 MiB |  |  |  |
| `t1-mapdamage` | mapDamage 2.2.3 | 83.8 s | 83.3 s to 85.3 s | 83.7 s | 207 MiB |  | 30× |  |
| `t1-profile-pmdtools` | damageprofiler-rs | 2.25 s | 2.24 s to 2.25 s | 2.25 s | 6.5 MiB |  |  |  |
| `t1-pmdtools` | PMDtools 0.60 | 7.4 min | one run | 7.5 min | 14 MiB |  | 198× |  |
| `t1-profile` | damageprofiler-rs | 1.84 s | 1.84 s to 1.85 s | 1.84 s | 6.3 MiB |  |  |  |
| `t1-bam2prof` | bam2prof 1.1.3 | 4.38 s | 4.36 s to 4.45 s | 4.37 s | 12 MiB |  | 2.4× |  |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 5.28 s | 5.24 s to 5.32 s | 5.28 s | 22 MiB |  | 2.9× |  |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 3.62 s | 3.62 s to 3.64 s | 3.62 s | 22 MiB | 9.46 s | 2.0× | 7.1× |

What could not be matched:

- `t1-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler-0.4.9`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: runs on Java 8, for which it was released.
- `t1-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t1-pmdshodh`: also scores every read, for its histogram of scores.
- `t1-metadmg`: needs the reads grouped by name.


#### `barley-tu1117`, 692,464 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 278 ms | 277 ms to 281 ms | 276 ms | 6.5 MiB |  |  |  |
| `t1-damageprofiler` | DamageProfiler 1.1 | 4.63 s | 4.57 s to 4.75 s | 7.47 s | 4.6 GiB |  | 17× |  |
| `t1-damageprofiler-0.4.9` | DamageProfiler 0.4.9 | 5.22 s | 5.19 s to 5.26 s | 6.34 s | 1.4 GiB |  | 19× |  |
| `t1-profile-mapdamage` | damageprofiler-rs | 2.56 s | 2.55 s to 2.56 s | 2.55 s | 1.1 GiB |  |  |  |
| `t1-mapdamage` | mapDamage 2.2.3 | 17.5 s | 17.1 s to 17.9 s | 17.4 s | 208 MiB |  | 6.8× |  |
| `t1-profile-pmdtools` | damageprofiler-rs | 424 ms | 423 ms to 424 ms | 422 ms | 6.4 MiB |  |  |  |
| `t1-pmdtools` | PMDtools 0.60 | 46.9 s | 46.5 s to 47.2 s | 47.2 s | 14 MiB |  | 111× |  |
| `t1-profile` | damageprofiler-rs | 330 ms | 329 ms to 330 ms | 328 ms | 6.4 MiB |  |  |  |
| `t1-bam2prof` | bam2prof 1.1.3 | 536 ms | 531 ms to 545 ms | 530 ms | 12 MiB |  | 1.6× |  |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 886 ms | 868 ms to 888 ms | 883 ms | 11 MiB |  | 2.7× |  |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 508 ms | 499 ms to 511 ms | 505 ms | 19 MiB | 1.05 s | 1.5× | 4.7× |

What could not be matched:

- `t1-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t1-damageprofiler-0.4.9`: has no option to leave its plots out; the counterpart draws the same plots.
- `t1-damageprofiler-0.4.9`: runs on Java 8, for which it was released.
- `t1-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t1-pmdshodh`: also scores every read, for its histogram of scores.
- `t1-metadmg`: needs the reads grouped by name.


### T2: Default run as users start it, with plots

#### `tu7`, 21,321 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t2-legacy` | damageprofiler-rs | 21 ms | 20 ms to 21 ms | 19 ms | 6.1 MiB |  |  |  |
| `t2-damageprofiler` | DamageProfiler 1.1 | 1.27 s | 1.26 s to 1.28 s | 1.83 s | 268 MiB |  | 61× |  |
| `t2-damageprofiler-default-heap` | DamageProfiler 1.1 | 1.27 s | 1.26 s to 1.27 s | 1.80 s | 277 MiB |  | 61× |  |
| `t2-profile` | damageprofiler-rs | 25 ms | 25 ms to 25 ms | 23 ms | 6.5 MiB |  |  |  |
| `t2-mapdamage` | mapDamage 2.2.3 | 3.43 s | 3.40 s to 3.48 s | 3.31 s | 211 MiB |  | 138× |  |

What could not be matched:

- `t2-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t2-damageprofiler-default-heap`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t2-damageprofiler-default-heap`: Java has 1 GB, as Bioconda's start script sets it; a run that fails for lack of memory is reported as such.


#### `jk2134`, 30,067 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t2-legacy` | damageprofiler-rs | 28 ms | 27 ms to 29 ms | 26 ms | 6.2 MiB |  |  |  |
| `t2-damageprofiler` | DamageProfiler 1.1 | 1.35 s | 1.33 s to 1.38 s | 4.13 s | 423 MiB |  | 48× |  |
| `t2-damageprofiler-default-heap` | DamageProfiler 1.1 | 1.36 s | 1.34 s to 1.37 s | 4.02 s | 435 MiB |  | 49× |  |
| `t2-profile` | damageprofiler-rs | 33 ms | 33 ms to 34 ms | 31 ms | 6.5 MiB |  |  |  |
| `t2-mapdamage` | mapDamage 2.2.3 | 3.75 s | 3.72 s to 3.81 s | 3.61 s | 216 MiB |  | 113× |  |

What could not be matched:

- `t2-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t2-damageprofiler-default-heap`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t2-damageprofiler-default-heap`: Java has 1 GB, as Bioconda's start script sets it; a run that fails for lack of memory is reported as such.


#### `jorgen533`, 15,438 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t2-legacy` | damageprofiler-rs | 22 ms | 22 ms to 24 ms | 20 ms | 6.7 MiB |  |  |  |
| `t2-damageprofiler` | DamageProfiler 1.1 | 1.31 s | 1.29 s to 1.32 s | 3.93 s | 352 MiB |  | 59× |  |
| `t2-damageprofiler-default-heap` | DamageProfiler 1.1 | 1.33 s | 1.31 s to 1.34 s | 4.08 s | 373 MiB |  | 60× |  |
| `t2-profile` | damageprofiler-rs | 25 ms | 25 ms to 26 ms | 23 ms | 11 MiB |  |  |  |
| `t2-mapdamage` | mapDamage 2.2.3 | 3.36 s | 3.33 s to 3.39 s | 3.24 s | 215 MiB |  | 133× |  |

What could not be matched:

- `t2-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t2-damageprofiler-default-heap`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t2-damageprofiler-default-heap`: Java has 1 GB, as Bioconda's start script sets it; a run that fails for lack of memory is reported as such.


#### `motala12-1m`, 1,000,660 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t2-legacy` | damageprofiler-rs | 486 ms | 484 ms to 489 ms | 485 ms | 6.5 MiB |  |  |  |
| `t2-damageprofiler` | DamageProfiler 1.1 | 6.59 s | 6.43 s to 6.67 s | 11.0 s | 5.0 GiB |  | 14× |  |
| `t2-damageprofiler-default-heap` | DamageProfiler 1.1 | exit code 1: Exception in thread "main" java.lang.OutOfMemoryError: Java heap space | | | | | | |
| `t2-profile` | damageprofiler-rs | 2.60 s | 2.59 s to 2.61 s | 2.59 s | 464 MiB |  |  |  |
| `t2-mapdamage` | mapDamage 2.2.3 | 29.0 s | 28.0 s to 29.1 s | 28.9 s | 213 MiB |  | 11× |  |

What could not be matched:

- `t2-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.


### T3: One profile per reference sequence

#### `calculus-b61`, 945,005 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t3-legacy` | damageprofiler-rs | 617 ms | 612 ms to 619 ms | 610 ms | 7.7 MiB |  |  |  |
| `t3-damageprofiler` | DamageProfiler 1.1 | 8.76 s | 8.72 s to 8.81 s | 14.2 s | 974 MiB |  | 14× |  |
| `t3-profile` | damageprofiler-rs | 936 ms | 936 ms to 946 ms | 934 ms | 21 MiB |  |  |  |
| `t3-mapdamage` | mapDamage 2.2.3 | 28.0 s | 27.5 s to 29.5 s | 28.0 s | 207 MiB |  | 30× |  |
| `t3-bam2prof` | bam2prof 1.1.3 | 1.38 s | 1.37 s to 1.38 s | 1.36 s | 14 MiB | 261 ms | 1.5× | 1.8× |
| `t3-metadmg` | metaDMG-cpp 0.5.4 | 1.12 s | 1.11 s to 1.13 s | 1.12 s | 18 MiB | 2.44 s | 1.2× | 3.8× |
| `t3-fit` | damageprofiler-rs | 967 ms | 963 ms to 973 ms | 964 ms | 7.3 MiB |  |  |  |
| `t3-pydamage` | PyDamage 1.0 | 25.4 s | 25.4 s to 25.4 s | 25.4 s | 1.2 GiB | 262 ms | 26× | 27× |

What could not be matched:

- `t3-damageprofiler`: Java uses more than one core: it compiles and frees memory in threads of its own.
- `t3-damageprofiler`: has no option to leave its plots out; the counterpart draws the same plots.
- `t3-bam2prof`: writes the two substitution profiles only, no lengths, edit distances or composition.
- `t3-metadmg`: needs the reads grouped by name.
- `t3-pydamage`: fits C>T at the 5' end only; the counterpart fits both ends and the damage model of mapDamage as well.


### T4: Estimating the damage model

#### `jorgen533`, 15,438 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t4-fit` | damageprofiler-rs | 34 ms | 34 ms to 35 ms | 32 ms | 6.1 MiB |  |  |  |
| `t4-fit-mcmc` | damageprofiler-rs | 1.09 s | 1.08 s to 1.09 s | 1.08 s | 10 MiB |  |  |  |
| `t4-mapdamage` | mapDamage 2.2.3 | 89.0 s | 87.4 s to 89.5 s | 88.4 s | 806 MiB |  | 82× |  |
| `t4-ngsbriggs` | ngsBriggs 0.2.0 | 438 ms | 436 ms to 441 ms | 435 ms | 4.0 MiB |  | 13× |  |
| `t4-metadmg` | metaDMG-cpp 0.5.4 | 69 ms | 67 ms to 72 ms | 66 ms | 5.7 MiB | 48 ms | 2.0× | 3.4× |
| `t4-pydamage` | PyDamage 1.0 | 1.32 s | 1.31 s to 1.33 s | 1.33 s | 207 MiB | 10 ms | 38× | 39× |

What could not be matched:

- `t4-mapdamage`: also draws its plots, those of the chain among them.
- `t4-ngsbriggs`: takes single-end reads of 30 bases and more only.
- `t4-metadmg`: needs the reads grouped by name.
- `t4-pydamage`: fits C>T at the 5' end only.


#### `motala12-1m`, 1,000,660 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t4-fit` | damageprofiler-rs | 528 ms | 528 ms to 530 ms | 525 ms | 6.3 MiB |  |  |  |
| `t4-fit-mcmc` | damageprofiler-rs | 3.39 s | 3.38 s to 3.41 s | 3.38 s | 450 MiB |  |  |  |
| `t4-mapdamage` | mapDamage 2.2.3 | 2.0 min | 1.9 min to 2.0 min | 1.9 min | 592 MiB |  | 35× |  |
| `t4-ngsbriggs` | ngsBriggs 0.2.0 | 1.32 s | 1.31 s to 1.32 s | 1.32 s | 4.0 MiB |  | 2.5× |  |
| `t4-metadmg` | metaDMG-cpp 0.5.4 | 1.04 s | 1.02 s to 1.04 s | 1.03 s | 21 MiB | 2.18 s | 2.0× | 6.1× |
| `t4-pydamage` | PyDamage 1.0 | 9.26 s | 9.21 s to 9.27 s | 9.27 s | 333 MiB | 284 ms | 18× | 18× |

What could not be matched:

- `t4-mapdamage`: also draws its plots, those of the chain among them.
- `t4-ngsbriggs`: takes single-end reads of 30 bases and more only.
- `t4-metadmg`: needs the reads grouped by name.
- `t4-pydamage`: fits C>T at the 5' end only.


### T5: Rescaling base qualities

#### `jorgen533`, 15,438 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t5-rescale` | damageprofiler-rs | 1.14 s | 1.13 s to 1.14 s | 1.13 s | 10 MiB |  |  |  |
| `t5-mapdamage` | mapDamage 2.2.3 | 87.6 s | 86.7 s to 90.3 s | 87.0 s | 818 MiB |  | 77× |  |
| `t5-rescale-only` | damageprofiler-rs | 38 ms | 37 ms to 38 ms | 36 ms | 10 MiB |  |  |  |
| `t5-mapdamage-rescale-only` | mapDamage 2.2.3 | 2.38 s | 2.37 s to 2.39 s | 2.29 s | 213 MiB |  | 63× |  |

What could not be matched:

- `t5-mapdamage`: also draws its plots, those of the chain among them.


#### `motala12-1m`, 1,000,660 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t5-rescale` | damageprofiler-rs | 6.45 s | 6.44 s to 6.46 s | 6.43 s | 451 MiB |  |  |  |
| `t5-mapdamage` | mapDamage 2.2.3 | 2.5 min | 2.5 min to 2.5 min | 2.5 min | 655 MiB |  | 23× |  |
| `t5-rescale-only` | damageprofiler-rs | 3.17 s | 3.06 s to 3.24 s | 3.17 s | 451 MiB |  |  |  |
| `t5-mapdamage-rescale-only` | mapDamage 2.2.3 | 32.8 s | 32.6 s to 33.0 s | 32.7 s | 210 MiB |  | 10× |  |

What could not be matched:

- `t5-mapdamage`: also draws its plots, those of the chain among them.


### T6: Scoring reads for damage and filtering by score

#### `jorgen533`, 15,438 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t6-score` | damageprofiler-rs | 20 ms | 20 ms to 21 ms | 19 ms | 5.9 MiB |  |  |  |
| `t6-pmdshodh` | pmdshodh 0.4.2 | 28 ms | 27 ms to 29 ms | 26 ms | 9.0 MiB |  | 1.4× |  |
| `t6-score-pmdtools` | damageprofiler-rs | 33 ms | 32 ms to 33 ms | 31 ms | 5.9 MiB |  |  |  |
| `t6-pmdtools` | PMDtools 0.60 | 1.51 s | 1.50 s to 1.57 s | 1.52 s | 13 MiB |  | 46× |  |
| `t6-score-reference` | damageprofiler-rs | 33 ms | 32 ms to 33 ms | 31 ms | 6.0 MiB |  |  |  |
| `t6-pmdtools-eager` | PMDtools 0.60 | 1.48 s | 1.46 s to 1.52 s | 1.50 s | 13 MiB |  | 45× |  |
| `t6-score-table` | damageprofiler-rs | 24 ms | 23 ms to 24 ms | 22 ms | 5.0 MiB |  |  |  |
| `t6-metadmg` | metaDMG-cpp 0.5.4 | 41 ms | 40 ms to 41 ms | 39 ms | 4.7 MiB |  | 1.7× |  |

What could not be matched:

- `t6-metadmg`: writes scores and cannot filter.


#### `motala12-1m`, 1,000,660 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t6-score` | damageprofiler-rs | 762 ms | 760 ms to 771 ms | 760 ms | 6.1 MiB |  |  |  |
| `t6-pmdshodh` | pmdshodh 0.4.2 | 1.24 s | 1.23 s to 1.30 s | 1.24 s | 19 MiB |  | 1.6× |  |
| `t6-score-pmdtools` | damageprofiler-rs | 1.42 s | 1.42 s to 1.44 s | 1.42 s | 6.2 MiB |  |  |  |
| `t6-pmdtools` | PMDtools 0.60 | 77.4 s | 77.1 s to 79.4 s | 77.9 s | 14 MiB |  | 54× |  |
| `t6-score-reference` | damageprofiler-rs | 1.43 s | 1.42 s to 1.44 s | 1.43 s | 6.3 MiB |  |  |  |
| `t6-pmdtools-eager` | PMDtools 0.60 | 77.9 s | 77.6 s to 78.4 s | 79.2 s | 783 MiB |  | 54× |  |
| `t6-score-table` | damageprofiler-rs | 1.06 s | 1.06 s to 1.09 s | 1.06 s | 5.2 MiB |  |  |  |
| `t6-metadmg` | metaDMG-cpp 0.5.4 | 1.68 s | 1.67 s to 1.70 s | 1.67 s | 5.0 MiB |  | 1.6× |  |

What could not be matched:

- `t6-metadmg`: writes scores and cannot filter.


#### `hg00096-chr20`, 2,924,253 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t6-score` | damageprofiler-rs | 2.80 s | 2.80 s to 2.83 s | 2.80 s | 5.9 MiB |  |  |  |
| `t6-pmdshodh` | pmdshodh 0.4.2 | 4.42 s | 4.40 s to 4.43 s | 4.42 s | 19 MiB |  | 1.6× |  |
| `t6-score-pmdtools` | damageprofiler-rs | 5.24 s | 5.23 s to 5.25 s | 5.24 s | 6.0 MiB |  |  |  |
| `t6-pmdtools` | PMDtools 0.60 | 5.8 min | one run | 5.9 min | 14 MiB |  | 67× |  |
| `t6-score-reference` | damageprofiler-rs | 5.24 s | 5.22 s to 5.24 s | 5.23 s | 6.2 MiB |  |  |  |
| `t6-pmdtools-eager` | PMDtools 0.60 | 5.6 min | one run | 5.7 min | 64 MiB |  | 65× |  |
| `t6-score-table` | damageprofiler-rs | 3.70 s | 3.69 s to 3.72 s | 3.70 s | 5.4 MiB |  |  |  |
| `t6-metadmg` | metaDMG-cpp 0.5.4 | 5.90 s | 5.89 s to 5.93 s | 5.89 s | 5.3 MiB |  | 1.6× |  |

What could not be matched:

- `t6-metadmg`: writes scores and cannot filter.


### T7: Trimming and masking the ends of reads

#### `jorgen533`, 15,438 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t7-trim` | damageprofiler-rs | 32 ms | 31 ms to 32 ms | 30 ms | 5.7 MiB |  |  |  |
| `t7-bamutil` | bamUtil 1.0.15 | 76 ms | 75 ms to 77 ms | 73 ms | 3.8 MiB |  | 2.4× |  |
| `t7-trim-only-damage` | damageprofiler-rs | 47 ms | 46 ms to 47 ms | 45 ms | 11 MiB |  |  |  |
| `t7-pmd-mask` | pmd-mask 0.3.2 | 53 ms | 53 ms to 58 ms | 50 ms | 6.2 MiB |  | 1.1× |  |

What could not be matched:

- `t7-pmd-mask`: finds how far to mask for each reference sequence and strand, the counterpart for all reads together.


#### `motala12-1m`, 1,000,660 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t7-trim` | damageprofiler-rs | 2.12 s | 2.11 s to 2.12 s | 2.11 s | 6.2 MiB |  |  |  |
| `t7-bamutil` | bamUtil 1.0.15 | 8.06 s | 8.05 s to 8.09 s | 8.05 s | 5.5 MiB |  | 3.8× |  |
| `t7-trim-only-damage` | damageprofiler-rs | 2.96 s | 2.95 s to 2.97 s | 2.95 s | 452 MiB |  |  |  |
| `t7-pmd-mask` | pmd-mask 0.3.2 | 3.62 s | 3.60 s to 3.64 s | 3.61 s | 6.8 MiB |  | 1.2× |  |

What could not be matched:

- `t7-pmd-mask`: finds how far to mask for each reference sequence and strand, the counterpart for all reads together.


#### `hg00096-chr20`, 2,924,253 reads

| Command | Tool | Wall time | Slowest and fastest run | Processor time | Peak memory | Preparation | Time against ours | With preparation |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `t7-trim` | damageprofiler-rs | 7.98 s | 7.96 s to 8.04 s | 7.96 s | 6.2 MiB |  |  |  |
| `t7-bamutil` | bamUtil 1.0.15 | 20.1 s | 20.0 s to 20.1 s | 20.0 s | 7.0 MiB |  | 2.5× |  |
| `t7-trim-only-damage` | damageprofiler-rs | 8.60 s | 8.58 s to 8.63 s | 8.59 s | 69 MiB |  |  |  |
| `t7-pmd-mask` | pmd-mask 0.3.2 | 11.5 s | 11.4 s to 12.0 s | 11.5 s | 6.7 MiB |  | 1.3× |  |

What could not be matched:

- `t7-pmd-mask`: finds how far to mask for each reference sequence and strand, the counterpart for all reads together.

<!-- end -->

## Next to the paper

The DamageProfiler paper timed DamageProfiler and mapDamage on five samples. Four of them are repeated here; Loschbour ran [once](#whole-genomes). Machine, versions and in part the number of reads are others, so only ratios can be compared: `motala12-1m` has 1 million of the 94.8 million reads. [The decision record](decisions/0041-benchmark-inputs.md) has the details.

<!-- paper -->

| Input | mapDamage against DamageProfiler, in the paper | Here | mapDamage against `profile` | DamageProfiler against `legacy` |
| --- | ---: | ---: | ---: | ---: |
| `tu7` | 1.6× | 2.7× | 138× | 61× |
| `jk2134` | 2.0× | 2.8× | 113× | 48× |
| `jorgen533` | 4.6× | 2.6× | 133× | 59× |
| `motala12-1m` | 9.5× | 4.4× | 11× | 14× |

<!-- end -->

## Whole genomes

The two large samples of the paper were run in full once, on 2026-12-29, and are not part of the tables above: Motala12 with 94.8 million reads and Loschbour with 870.7 million.

| Command | Motala12 | Memory | Loschbour | Memory |
| --- | ---: | ---: | ---: | ---: |
| `legacy` | 39 s | 197 MiB | 5.6 min | 196 MiB |
| `legacy --threads 8` | 5.7 s | 217 MiB | 46 s | 221 MiB |
| DamageProfiler 1.1 | 6.8 min | 8.4 GiB | out of memory after 44 min, with 40 GB for Java | |
| `profile --emit mapdamage-2.2.3`, with plots and report | 73 s | 375 MiB | 10.6 min | 361 MiB |
| mapDamage 2.2.3, `--no-stats --no-plot` | 43 min | 210 MiB | not run | |

- **DamageProfiler against `legacy`**: 10 times as long on Motala12, with the same ten files, byte for byte. DamageProfiler keeps values for every read in memory. On chromosome 3 of Loschbour, 59.1 million reads, it takes 3.4 minutes against 23 s, again with the same ten files.
- **mapDamage against `profile`**: 35 times as long on Motala12, with the same three tables. On 1 million reads the factor is 11, because reading the reference takes most of `profile`'s time there.
- **How sure this is:** each command ran once. mapDamage and DamageProfiler ran next to each other or next to other work on the same machine, so their times may be somewhat too long.
- **The files** come from the copies in the Sequence Read Archive, ERR577498 and ERR577490, made into BAM as [the decision record](decisions/0041-benchmark-inputs.md) says. That of Loschbour has 28.7 GB and not the 50.7 GB of the submitted file, since read names and other tags are not in the archive.

## More threads

![Wall time by number of threads](images/benchmarks/threads.svg)

`legacy` takes nearly the same time as `profile` and is left out of the chart. Two to four threads gain less than they could, because each thread either unpacks or counts for the whole run. [The decision record](decisions/0043-scaling.md) has more.

<!-- threads -->

| Command | Tool | 1 | 2 | 4 | 8 | 16 | Speed-up |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 4.58 s | 2.87 s | 1.80 s | 645 ms | 446 ms | 10× |
| `t1-profile-mapdamage` | damageprofiler-rs | 9.61 s | 7.95 s | 3.19 s | 2.23 s | 1.36 s | 7.1× |
| `t1-profile-pmdtools` | damageprofiler-rs | 6.39 s | 4.68 s | 1.78 s | 1.03 s | 578 ms | 11× |
| `t1-profile` | damageprofiler-rs | 4.95 s | 3.27 s | 1.77 s | 704 ms | 456 ms | 11× |
| `t1-pmdshodh` | pmdshodh 0.4.2 | 14.8 s | 8.66 s | 4.42 s | 2.86 s | 2.33 s | 6.4× |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 9.69 s | 9.71 s | 9.73 s | 9.59 s | 9.61 s | 1.0× |

<!-- end -->

## More reads

![Wall time by number of reads](images/benchmarks/size.svg)

<!-- sizes -->

| Command | Tool | 100,084 reads | 1,000,660 reads | 10,001,600 reads |
| --- | --- | ---: | ---: | ---: |
| `t1-legacy` | damageprofiler-rs | 68 ms, 6.4 MiB | 493 ms, 6.5 MiB | 4.58 s, 6.5 MiB |
| `t1-damageprofiler` | DamageProfiler 1.1 | 2.53 s, 3.8 GiB | 6.56 s, 3.8 GiB | 46.5 s, 4.0 GiB |
| `t1-metadmg` | metaDMG-cpp 0.5.4 | 109 ms, 7.2 MiB | 973 ms, 21 MiB | 9.69 s, 22 MiB |
| `t1-mapdamage` | mapDamage 2.2.3 | 4.70 s, 210 MiB | 27.6 s, 218 MiB | 4.4 min, 213 MiB |

<!-- end -->

## With a cold cache

All other times are with the input in memory already. For these, the 701 MB file of 10 million reads was written past the page cache, so that the run had to read it from the disk. Median of three runs for `legacy`, one run for DamageProfiler:

| Command | Threads | Cold | Warm |
| --- | ---: | ---: | ---: |
| `legacy` | 1 | 4.60 s | 4.57 s |
| `legacy` | 16 | 0.47 s | 0.45 s |
| DamageProfiler 1.1 | 1 | 47.2 s | 46.9 s |

The built-in disk reads the file in 0.1 to 0.2 s. A network file system can be far slower, and then the disk decides the time of a fast tool.

## What was compared

<!-- compared -->

| Command | Input | Threads | Has to be the same | Allowed difference | Found |
| --- | --- | ---: | --- | ---: | --- |
| `t1-bam2prof` | `barley-tu1117` | 1 | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 0.005 | 50 frequencies, largest difference 0.00000 (0.1550 against 0.1550 at 3' position 1 of all) |
| `t1-bam2prof` | `hg00096-chr20` | 1 | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 0.005 | 50 frequencies, largest difference 0.00291 (0.0465 against 0.0436 at 5' position 1 of all) |
| `t1-bam2prof` | `jk2134` | 1 | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 0.005 | 50 frequencies, largest difference 0.00000 (0.0524 against 0.0524 at 5' position 2 of all) |
| `t1-bam2prof` | `jorgen533` | 1 | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 0.005 | 50 frequencies, largest difference 0.00000 (0.0108 against 0.0108 at 3' position 9 of all) |
| `t1-bam2prof` | `motala12-1m` | 1 | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 0.005 | 50 frequencies, largest difference 0.00000 (0.0136 against 0.0136 at 3' position 1 of all) |
| `t1-bam2prof` | `tu7` | 1 | C>T at the 5' end and G>A at the 3' end, the same for merged and single reads; of a pair it counts the 5' end of the first read and the 3' end of the second only | 0.005 | 50 frequencies, largest difference 0.00000 (0.1138 against 0.1138 at 3' position 4 of all) |
| `t1-damageprofiler` | `barley-tu1117` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `hg00096-chr20` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `jk2134` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `jorgen533` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `motala12-100k` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `motala12-10m` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `motala12-1m` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler` | `tu7` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t1-damageprofiler-0.4.9` | `barley-tu1117` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `hg00096-chr20` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `jk2134` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `jorgen533` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `motala12-100k` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `motala12-10m` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `motala12-1m` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-damageprofiler-0.4.9` | `tu7` | 1 | 5pCtoT_freq.txt and 3pGtoA_freq.txt, apart from the comment lines | 0 | 2 of 2 files are the same |
| `t1-mapdamage` | `barley-tu1117` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `hg00096-chr20` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `jk2134` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `jorgen533` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `motala12-100k` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `motala12-10m` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `motala12-1m` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-mapdamage` | `tu7` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t1-metadmg` | `barley-tu1117` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00021 (0.0231 against 0.0229 at 3' position 4 of all) |
| `t1-metadmg` | `hg00096-chr20` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00019 (0.0434 against 0.0436 at 5' position 1 of all) |
| `t1-metadmg` | `jk2134` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0467 against 0.0467 at 3' position 2 of all) |
| `t1-metadmg` | `jorgen533` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0089 against 0.0089 at 5' position 14 of all) |
| `t1-metadmg` | `motala12-100k` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0014 against 0.0014 at 5' position 19 of all) |
| `t1-metadmg` | `motala12-10m` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0019 against 0.0019 at 3' position 9 of all) |
| `t1-metadmg` | `motala12-10m` | 2 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0019 against 0.0019 at 3' position 9 of all) |
| `t1-metadmg` | `motala12-10m` | 4 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0019 against 0.0019 at 3' position 9 of all) |
| `t1-metadmg` | `motala12-10m` | 8 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0019 against 0.0019 at 3' position 9 of all) |
| `t1-metadmg` | `motala12-10m` | 16 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0019 against 0.0019 at 3' position 9 of all) |
| `t1-metadmg` | `motala12-1m` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 (0.0028 against 0.0028 at 5' position 5 of all) |
| `t1-metadmg` | `tu7` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00002 (0.0796 against 0.0796 at 5' position 6 of all) |
| `t1-pmdshodh` | `barley-tu1117` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00001 (0.0054 against 0.0054 at 5' position 25 of all) |
| `t1-pmdshodh` | `hg00096-chr20` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00004 (0.0436 against 0.0436 at 5' position 1 of all) |
| `t1-pmdshodh` | `jk2134` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `jorgen533` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `motala12-10m` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `motala12-10m` | 2 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `motala12-10m` | 4 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `motala12-10m` | 8 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `motala12-10m` | 16 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `motala12-1m` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdshodh` | `tu7` | 1 | C>T at the 5' end and G>A at the 3' end, within the difference of the read filters | 0.001 | 50 frequencies, largest difference 0.00000 |
| `t1-pmdtools` | `barley-tu1117` | 1 | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | 0.005 | 81 numbers differ, by at most 0.00002 |
| `t1-pmdtools` | `hg00096-chr20` | 1 | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | 0.005 | 214 numbers differ, by at most 0.00012 |
| `t1-pmdtools` | `jk2134` | 1 | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | 0.005 | 3 numbers differ, by at most 0.00001 |
| `t1-pmdtools` | `jorgen533` | 1 | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | 0.005 | 15 numbers differ, by at most 0.00022 |
| `t1-pmdtools` | `motala12-1m` | 1 | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | 0.005 | 84 numbers differ, by at most 0.00002 |
| `t1-pmdtools` | `tu7` | 1 | every number of deamination.txt, apart from reads with a deletion and a clip or insertion, whose bases PMDtools pairs wrongly (D-29) | 0.005 | 3 numbers differ, by at most 0.00023 |
| `t2-damageprofiler` | `barley-tu1117` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler` | `jk2134` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler` | `jorgen533` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler` | `motala12-1m` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler` | `tu7` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler-default-heap` | `jk2134` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler-default-heap` | `jorgen533` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-damageprofiler-default-heap` | `tu7` | 1 | the nine text files and dmgprof.json, byte for byte | 0 | 10 of 10 files are the same |
| `t2-mapdamage` | `barley-tu1117` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t2-mapdamage` | `jk2134` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t2-mapdamage` | `jorgen533` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t2-mapdamage` | `motala12-1m` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t2-mapdamage` | `tu7` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t3-bam2prof` | `calculus-b61` | 1 | C>T at the 5' end and G>A at the 3' end of every reference, within the difference of the read filters | 0.001 | 350 frequencies, largest difference 0.00000 (0.0341 against 0.0341 at 5' position 24 of NC_021175.1) |
| `t3-damageprofiler` | `calculus-b61` | 1 | the nine text files and dmgprof.json of every reference, byte for byte | 0 | 80 of 80 files are the same |
| `t3-mapdamage` | `calculus-b61` | 1 | misincorporation.txt, dnacomp.txt and lgdistribution.txt, apart from the comment lines and the order of the rows of the last (D-22) | 0 | 3 of 3 files are the same |
| `t3-metadmg` | `calculus-b61` | 1 | C>T at the 5' end and G>A at the 3' end of every reference, within the difference of the read filters | 0.001 | 400 frequencies, largest difference 0.00003 (0.0431 against 0.0431 at 3' position 9 of NC_021175.1) |
| `t3-pydamage` | `calculus-b61` | 1 | the fitted damage of every reference, within the difference of the two models | 0.05 | NC_009009.1 0.0350 against 0.0405, NC_014363.1 0.0230 against 0.0244, NC_016610.1 0.0260 against 0.0342, NC_016630.1 0.0300 against 0.0392, and 3 more |
| `t4-mapdamage` | `jorgen533` | 1 | the posterior means, within the spread of a random chain | 0.05 | delta_d 0.0003 against 0.0038, delta_s 0.0950 against 0.0918, lambda 0.3382 against 0.2981 |
| `t4-mapdamage` | `motala12-1m` | 1 | the posterior means, within the spread of a random chain | 0.05 | delta_d 0.0016 against 0.0003, delta_s 0.0546 against 0.0529, lambda 0.5250 against 0.5135 |
| `t4-metadmg` | `jorgen533` | 1 | the amplitude of the decay, within the difference of the two models | 0.05 | amplitude 0.0291 against 0.0291 |
| `t4-metadmg` | `motala12-1m` | 1 | the amplitude of the decay, within the difference of the two models | 0.05 | amplitude 0.0117 against 0.0117 |
| `t4-ngsbriggs` | `jorgen533` | 1 | lambda, delta_d and delta_s, within the confidence intervals of both | 0.05 | delta_d 0.0069 against 0.0036, delta_s 0.0833 against 0.0903, lambda 0.3171 against 0.2910 |
| `t4-ngsbriggs` | `motala12-1m` | 1 | lambda, delta_d and delta_s, within the confidence intervals of both | 0.05 | delta_d 0.0020 against 0.0003, delta_s 0.0501 against 0.0527, lambda 0.5384 against 0.5126 |
| `t4-pydamage` | `jorgen533` | 1 | the amplitude of the decay, within the difference of the two models | 0.05 | all 0.0380 against 0.0372 |
| `t4-pydamage` | `motala12-1m` | 1 | the amplitude of the decay, within the difference of the two models | 0.05 | all 0.0140 against 0.0135 |
| `t5-mapdamage` | `jorgen533` | 1 | the reads apart from their qualities; the qualities within the spread of a random chain | 0 | all 15438 reads are the same |
| `t5-mapdamage` | `motala12-1m` | 1 | the reads apart from their qualities; the qualities within the spread of a random chain | 0 | all 1000660 reads are the same |
| `t5-mapdamage-rescale-only` | `jorgen533` | 1 | every read with its qualities | 0 | all 15438 reads are the same |
| `t5-mapdamage-rescale-only` | `motala12-1m` | 1 | every read with its qualities | 0 | all 1000660 reads are the same |
| `t6-metadmg` | `hg00096-chr20` | 1 | a score for every read; the models differ, so the scores are only correlated | 0.1 | correlation 0.905 over 2924253 reads |
| `t6-metadmg` | `jorgen533` | 1 | a score for every read; the models differ, so the scores are only correlated | 0.1 | correlation 1.000 over 15438 reads |
| `t6-metadmg` | `motala12-1m` | 1 | a score for every read; the models differ, so the scores are only correlated | 0.1 | correlation 1.000 over 1000660 reads |
| `t6-pmdshodh` | `hg00096-chr20` | 1 | the reads, apart from those that D-37 and D-64 describe | 0.01 | all 8638 reads are the same |
| `t6-pmdshodh` | `jorgen533` | 1 | the reads, apart from those that D-37 and D-64 describe | 0.01 | all 1170 reads are the same |
| `t6-pmdshodh` | `motala12-1m` | 1 | the reads, apart from those that D-37 and D-64 describe | 0.01 | all 12172 reads are the same |
| `t6-pmdtools` | `hg00096-chr20` | 1 | every read | 0 | all 8802 reads are the same |
| `t6-pmdtools` | `jorgen533` | 1 | every read | 0 | all 1170 reads are the same |
| `t6-pmdtools` | `motala12-1m` | 1 | every read | 0 | all 12174 reads are the same |
| `t6-pmdtools-eager` | `hg00096-chr20` | 1 | every read, apart from the tags MD and NM, which samtools calmd writes anew | 0 | all 8802 reads are the same |
| `t6-pmdtools-eager` | `jorgen533` | 1 | every read, apart from the tags MD and NM, which samtools calmd writes anew | 0 | all 1170 reads are the same |
| `t6-pmdtools-eager` | `motala12-1m` | 1 | every read, apart from the tags MD and NM, which samtools calmd writes anew | 0 | all 12174 reads are the same |
| `t7-bamutil` | `hg00096-chr20` | 1 | every read | 0 | all 2924253 reads are the same |
| `t7-bamutil` | `jorgen533` | 1 | every read | 0 | all 15438 reads are the same |
| `t7-bamutil` | `motala12-1m` | 1 | every read | 0 | all 1000660 reads are the same |
| `t7-pmd-mask` | `hg00096-chr20` | 1 | the number of reads; the lengths masked differ by D-66 and D-67 | 0 | of 2924253 reads 524159 differ, 0 are only in the original's output and 0 only in ours |
| `t7-pmd-mask` | `jorgen533` | 1 | the number of reads; the lengths masked differ by D-66 and D-67 | 0 | of 15438 reads 10284 differ, 0 are only in the original's output and 0 only in ours |
| `t7-pmd-mask` | `motala12-1m` | 1 | the number of reads; the lengths masked differ by D-66 and D-67 | 0 | of 1000660 reads 13990 differ, 0 are only in the original's output and 0 only in ours |

<!-- end -->

## The commands

Each ran in a folder with `reads.bam`, `reference.fa` and an empty folder `out`. "Given" was made before and not timed; "preparation" was timed by itself.

<!-- commands -->

`t1-legacy`, damageprofiler-rs:

```sh
damageprofiler-rs legacy -i reads.bam -r reference.fa -o out --threads {threads}
```

`t1-damageprofiler`, DamageProfiler 1.1:

```sh
damageprofiler -Xmx16g -i reads.bam -r reference.fa -o out
```

`t1-damageprofiler-0.4.9`, DamageProfiler 0.4.9:

```sh
damageprofiler -Xmx16g -i reads.bam -r reference.fa -o out
```

`t1-profile-mapdamage`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o out --emit mapdamage-2.2.3 --no-plots --no-report -@ {threads}
```

`t1-mapdamage`, mapDamage 2.2.3:

```sh
mapDamage -i reads.bam -r reference.fa -d out --no-stats --no-plot
```

`t1-profile-pmdtools`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -o out --emit pmdtools-0.60 --no-plots --no-report -@ {threads}
```

`t1-pmdtools`, PMDtools 0.60:

```sh
samtools view reads.bam | pmdtools --deamination > out/deamination.txt
```

`t1-profile`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -o out --pairs reads --window 25 --no-plots --no-report -@ {threads}
```

`t1-bam2prof`, bam2prof 1.1.3:

```sh
bam2prof -classic -length 25 -minl 0 -paired -o out/profile reads.bam
```

`t1-pmdshodh`, pmdshodh 0.4.2:

```sh
pmdshodh damage --range 25 -@ {threads} -o out/damage.json reads.bam
```

`t1-metadmg`, metaDMG-cpp 0.5.4:

```sh
samtools collate -@ 0 -o grouped.bam reads.bam  # preparation
metaDMG-cpp getdamage -n {threads} -l 0 -p 25 -r 0 -o out/damage grouped.bam
```

`t2-legacy`, damageprofiler-rs:

```sh
damageprofiler-rs legacy -i reads.bam -r reference.fa -o out --threads {threads}
```

`t2-damageprofiler`, DamageProfiler 1.1:

```sh
damageprofiler -Xmx16g -i reads.bam -r reference.fa -o out
```

`t2-damageprofiler-default-heap`, DamageProfiler 1.1:

```sh
damageprofiler -i reads.bam -r reference.fa -o out
```

`t2-profile`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o out --emit mapdamage-2.2.3 -@ {threads}
```

`t2-mapdamage`, mapDamage 2.2.3:

```sh
mapDamage -i reads.bam -r reference.fa -d out --no-stats
```

`t3-legacy`, damageprofiler-rs:

```sh
cut -f 1 reference.fa.fai > species.txt  # given
damageprofiler-rs legacy -i reads.bam -r reference.fa -o out -sf species.txt --threads {threads}
```

`t3-damageprofiler`, DamageProfiler 1.1:

```sh
cut -f 1 reference.fa.fai > species.txt  # given
damageprofiler -Xmx16g -i reads.bam -r reference.fa -o out -sf species.txt
```

`t3-profile`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o out --by reference --emit mapdamage-2.2.3 --no-plots --no-report -@ {threads}
```

`t3-mapdamage`, mapDamage 2.2.3:

```sh
mapDamage -i reads.bam -r reference.fa -d out --no-stats --no-plot
```

`t3-bam2prof`, bam2prof 1.1.3:

```sh
samtools index reads.bam  # preparation
bam2prof -meta -length 25 -minl 0 -paired -o out/profile reads.bam
```

`t3-metadmg`, metaDMG-cpp 0.5.4:

```sh
samtools collate -@ 0 -o grouped.bam reads.bam  # preparation
metaDMG-cpp getdamage -n {threads} -l 0 -p 25 -r 1 -o out/damage grouped.bam
```

`t3-fit`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -o out/profile --by reference --no-plots --no-report -@ {threads}
damageprofiler-rs fit -i out/profile/damageprofiler-rs.json -o out/fit -@ {threads}
```

`t3-pydamage`, PyDamage 1.0:

```sh
samtools index reads.bam  # preparation
pydamage -o out/pydamage analyze -w 12 -p {threads} reads.bam
```

`t4-fit`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -o out/profile --no-plots --no-report -@ {threads}
damageprofiler-rs fit -i out/profile/damageprofiler-rs.json -o out/fit -@ {threads}
```

`t4-fit-mcmc`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o out/profile --no-plots --no-report -@ {threads}
damageprofiler-rs fit -i out/profile/damageprofiler-rs.json -o out/fit --mcmc -@ {threads}
```

`t4-mapdamage`, mapDamage 2.2.3:

```sh
mapDamage -i reads.bam -r reference.fa -d out
```

`t4-ngsbriggs`, ngsBriggs 0.2.0:

```sh
ngsbriggs -m nb --write-params out/parameters.txt.gz reads.bam
```

`t4-metadmg`, metaDMG-cpp 0.5.4:

```sh
samtools collate -@ 0 -o grouped.bam reads.bam  # preparation
metaDMG-cpp getdamage -n {threads} -l 0 -p 12 -r 0 -o out/damage grouped.bam
metaDMG-cpp dfit out/damage.bdamage.gz --lib ds --threads {threads} --out out/fit
```

`t4-pydamage`, PyDamage 1.0:

```sh
samtools index reads.bam  # preparation
pydamage -o out/pydamage analyze -g -w 12 -p {threads} reads.bam
```

`t5-rescale`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o out/profile --no-plots --no-report -@ {threads}
damageprofiler-rs fit -i out/profile/damageprofiler-rs.json -o out/fit --mcmc -@ {threads}
damageprofiler-rs rescale -i reads.bam -r reference.fa -o out/rescaled.bam --correction out/fit/correction.tsv --compat mapdamage-2.2.3 -@ {threads}
```

`t5-mapdamage`, mapDamage 2.2.3:

```sh
mapDamage -i reads.bam -r reference.fa -d out --rescale --rescale-out out/rescaled.bam
```

`t5-rescale-only`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o given --no-plots --no-report  # given
damageprofiler-rs fit -i given/damageprofiler-rs.json -o table --mcmc --emit mapdamage-2.2.3  # given
damageprofiler-rs rescale -i reads.bam -r reference.fa -o out/rescaled.bam --correction table/compat/mapdamage/results_reads/Stats_out_MCMC_correct_prob.csv --compat mapdamage-2.2.3 -@ {threads}
```

`t5-mapdamage-rescale-only`, mapDamage 2.2.3:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o given --no-plots --no-report  # given
damageprofiler-rs fit -i given/damageprofiler-rs.json -o table --mcmc --emit mapdamage-2.2.3  # given
mapDamage -i reads.bam -r reference.fa -d table/compat/mapdamage/results_reads --rescale-only --rescale-out out/rescaled.bam
```

`t6-score`, damageprofiler-rs:

```sh
damageprofiler-rs score -i reads.bam -o out/kept.bam --threshold 3 --no-tag -@ {threads}
```

`t6-pmdshodh`, pmdshodh 0.4.2:

```sh
pmdshodh filter -t 3 -@ {threads} -o out/kept.bam reads.bam
```

`t6-score-pmdtools`, damageprofiler-rs:

```sh
damageprofiler-rs score -i reads.bam -o out/kept.bam --threshold 3 --no-tag --compat pmdtools-0.60 -@ {threads}
```

`t6-pmdtools`, PMDtools 0.60:

```sh
samtools view -h reads.bam | pmdtools --threshold 3 --header | samtools view -b -o out/kept.bam -
```

`t6-score-reference`, damageprofiler-rs:

```sh
damageprofiler-rs score -i reads.bam -r reference.fa -o out/kept.bam --threshold 3 --no-tag --compat pmdtools-0.60 -@ {threads}
```

`t6-pmdtools-eager`, PMDtools 0.60:

```sh
samtools calmd reads.bam reference.fa | pmdtools --threshold 3 --UDGminus --header | samtools view -b -o out/kept.bam -
```

`t6-score-table`, damageprofiler-rs:

```sh
damageprofiler-rs score -i reads.bam --table out/scores.tsv -@ {threads}
```

`t6-metadmg`, metaDMG-cpp 0.5.4:

```sh
metaDMG-cpp pmd -a 0 -@ {threads} reads.bam > out/scores.txt
```

`t7-trim`, damageprofiler-rs:

```sh
damageprofiler-rs trim -i reads.bam -o out/trimmed.bam --length-5p 2 --length-3p 2 --compat bamutil-1.0.15 -@ {threads}
```

`t7-bamutil`, bamUtil 1.0.15:

```sh
bam trimBam reads.bam out/trimmed.bam -L 2 -R 2 --noPhoneHome
```

`t7-trim-only-damage`, damageprofiler-rs:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o given --emit mapdamage-2.2.3 --no-plots --no-report  # given
damageprofiler-rs trim -i reads.bam -r reference.fa -o out/masked.bam --only-damage --profile given/damageprofiler-rs.json -@ {threads}
```

`t7-pmd-mask`, pmd-mask 0.3.2:

```sh
damageprofiler-rs profile -i reads.bam -r reference.fa -o given --emit mapdamage-2.2.3 --no-plots --no-report  # given
pmd-mask --quiet -f reference.fa -b reads.bam -m given/compat/mapdamage/results_reads/misincorporation.txt -O bam --compress-level 6 -o out/masked.bam
```

<!-- end -->

## Doing it again

```sh
cargo xtask data fetch --large tu7 cave-bear-mt   # the downloads of an input
cargo xtask bench setup                           # the original tools, about 8 GB
cargo xtask bench prepare tu7                     # the input
cargo xtask bench run --input tu7                 # the times
```

The inputs and their checksums are in [benchmarks/inputs.md](../benchmarks/inputs.md), tools and commands in [benchmarks/manifest.toml](../benchmarks/manifest.toml). The harness runs on macOS with Apple silicon only.
