# 0001: noodles is the library for SAM, BAM and CRAM

| | |
| --- | --- |
| Status | Accepted on 2026-12-18 |
| Issue | M0-08 |
| Open point | OP-07 in [PLAN.md](../../PLAN.md) |
| Evidence | [spikes/io-library](../../spikes/io-library), results in [spikes/io-library/results](../../spikes/io-library/results) |

## Decision

damageprofiler-rs reads SAM, BAM and CRAM with [noodles](https://github.com/zaeleus/noodles). [rust-htslib](https://github.com/rust-bio/rust-htslib) was the alternative.

The spike found no reason to take on a C dependency:

- **Correctness.** Both libraries decoded all 17 test files to the same records as samtools 1.25. noodles differs in two fields that CRAM does not store, and neither affects a damage profile (see [Correctness](#correctness)).
- **Throughput.** On one thread the two are within 9% of each other on every input. With threads, noodles is equal or faster on BAM. Its CRAM reader has no threading of its own, but about 60 lines on its public interface decode containers in parallel and pass rust-htslib from six workers up.
- **Packaging.** noodles builds with a Rust toolchain and a C compiler for libdeflate. rust-htslib also needs libclang, and it bundles htslib 1.19.1, six feature releases behind the samtools used here.

All access goes through the `RecordSource` trait, so a second backend can be added later without touching the counting code.

## What was compared

| | noodles | rust-htslib |
| --- | --- | --- |
| Version | noodles 0.122.0 (noodles-bam 0.101.0, noodles-cram 0.105.0, noodles-bgzf 0.55.0, noodles-sam 0.96.0) | rust-htslib 1.0.2 (hts-sys 2.2.1, which compiles its own copy of htslib 1.19.1) |
| DEFLATE | libdeflate 1.27.1 | libdeflate 1.27.1 |
| Licence | MIT | MIT (htslib: MIT and BSD) |

The reference decoder is samtools 1.25 with htslib 1.25, installed natively. The compiler is rustc 1.100.1 with `--release`, thin LTO and one codegen unit, as in the workspace. Timing uses hyperfine 2.0.0.

The machine is an Apple M3 Max (12 performance and 4 efficiency cores, 64 GB) on macOS 27.2.1. Linux was not measured.

## Data

`prepare.sh` downloads four files, checks their SHA-256 and derives everything else with samtools 1.25.

| Name | Source | Content |
| --- | --- | --- |
| ancient | `JK2067.bam` from nf-core/test-datasets, branch `eager` | Ancient human, bwa aln, single-end, 125,285 reads across the genome, mean length 48.5 |
| ancient ×100 | The file above concatenated 100 times | 12,528,500 reads, 633 MB BAM; the throughput input with ancient-DNA read structure |
| ancient21 | Reads of ancient on chromosome 21 | 1,479 reads; small enough to write in every CRAM variant |
| modern | `HG00096.chrom20` low-coverage BAM from the 1000 Genomes Project | Modern human, paired-end 100 bases, 2,931,500 reads, 7,247 of them unmapped |
| Reference | GRCh37 chromosomes 20 and 21 from Ensembl | |

CRAM files were written as version 3.0 and 3.1, and for 3.1 with the samtools profiles `fast`, `normal`, `small` and `archive`, with `archive` at level 9, with an embedded reference, with stored MD and NM, and without a reference (`no_ref`).

`codecs.sh` lists the block compression methods the files really contain ([results/codecs.tsv](../../spikes/io-library/results/codecs.tsv)): gzip, bzip2, rANS 4x8 order 0 and 1, rANS Nx16 in its order-0, order-1, 32-way, pack, RLE, stripe and cat variants, the adaptive arithmetic coder in order 0 and 1 with pack, RLE and stripe, fqzcomp, and the name tokeniser with both rANS and arithmetic back ends. That is every codec CRAM 3.1 added, next to those of 3.0. LZMA is the one method not covered: samtools never chose it, even with `use_lzma`.

## Method

Both libraries are driven by a small binary each (`spike-noodles`, `spike-htslib`) that decodes every record and hands the same fields to a shared sink: flags, reference, position, mapping quality, name, mate fields, template length, every CIGAR operation, every base, every quality and the MD tag.

- **Correctness** (`correctness.sh`). Each binary prints the records as SAM text. The text is compared with the output of `samtools view`, once byte for byte and once with the MD and NM tags removed.
- **Throughput** (`bench.sh`). The sink does what a profiler does per record, cheaply: it walks the CIGAR, counts bases, sums qualities and looks up MD. Each configuration runs once to warm up and five times for the result, with the file in the page cache. Before timing, the script checks that both libraries report the same sums, and that the sums do not change with threads.

"Workers" means the library's decompression threads for rust-htslib (`set_threads`) and for noodles on BAM (`bgzf::io::MultithreadedReader`). Zero workers means everything runs on the calling thread. For noodles on CRAM, any number above zero selects the container pool described under [Throughput](#throughput), which is spike code and not part of noodles.

## Results

### Correctness

rust-htslib printed the same bytes as samtools for all 17 files. noodles did so for both BAM files and for the four CRAM files that store MD and NM. For the other eleven it differs in exactly these two ways ([results/correctness.tsv](../../spikes/io-library/results/correctness.tsv)):

| Difference | Where | Cause | Effect on this project |
| --- | --- | --- | --- |
| No MD and NM tags | Every CRAM written against a reference without `store_md` and `store_nm` | A CRAM writer drops both tags. htslib recomputes them while decoding, noodles does not. | None on counts. With CRAM input, mismatches are computed from the reference, which the profiler holds anyway. |
| Mapping quality 255 instead of 0 | The 7,247 unmapped reads of the modern CRAM files | CRAM stores no mapping quality for unmapped reads. htslib fills in 0, noodles reports it as missing. | None. Unmapped reads are never counted. |

With MD and NM removed, noodles matches samtools on all ancient files. On the modern files the mapping quality of unmapped reads is the only remaining difference. Sequences, qualities, CIGAR strings, positions, mate fields, template lengths and all other tags are identical in every file.

Behaviour with a wrong or missing reference, tested on `ancient21.v30.cram` and `ancient21.v31.cram` (not scripted; a copy of the chromosome 21 FASTA with one base changed, then no `--reference` at all):

| Situation | noodles | rust-htslib |
| --- | --- | --- |
| Reference with one base changed inside the covered region | Error: reference sequence checksum mismatch | Error: MD5 checksum reference mismatch |
| No reference given | Error: missing reference sequence | Decodes correctly: it opens the FASTA path stored in the `UR` field of the header, after a failed attempt to fetch the sequence from the EBI by MD5 |

Neither library decodes against a wrong reference. That is the property a damage profiler cannot do without, because a mismatch against the wrong base is counted as damage.

### Throughput

Wall-clock seconds, mean of five runs. The standard deviation is below 3% of the mean except where noted. Full figures, including CPU time, are in [results/throughput.tsv](../../spikes/io-library/results/throughput.tsv).

| Input | Reads | Workers | rust-htslib | noodles |
| --- | ---: | ---: | ---: | ---: |
| BAM, ancient ×100 | 12.5 M | 0 | 3.14 | 3.42 |
| | | 2 | 1.85 | 1.82 |
| | | 8 | 1.86 | 1.81 |
| BAM, modern | 2.9 M | 0 | 1.31 | 1.24 |
| | | 2 | 0.55 | 0.49 |
| | | 8 | 0.56 | 0.49 |
| CRAM 3.0, modern | 2.9 M | 0 | 2.67 | 2.82 |
| | | 4 | 0.67 | 1.02 (pool) |
| | | 8 | 0.67 | 0.43 (pool) |
| CRAM 3.1, modern | 2.9 M | 0 | 2.05 | 2.04 |
| | | 4 | 0.67 | 0.77 (pool, ±12%) |
| | | 8 | 0.67 | 0.35 (pool) |
| CRAM 3.1 `archive`, modern | 2.9 M | 0 | 11.07 | 11.93 |
| | | 4 | 3.75 | 3.60 (pool) |
| | | 8 | 2.08 | 1.85 (pool) |
| CRAM 3.1 without reference, ancient ×100 | 12.5 M | 0 | 6.94 | 6.84 |
| | | 4 | 1.83 | 2.35 (pool, ±31%) |
| | | 8 | 1.83 | 1.24 (pool) |

On one thread that is 3.7 to 4.0 million ancient reads per second from BAM and 1.8 million from CRAM 3.1, for either library.

Three things follow from the table.

1. **One thread: no difference that matters.** noodles is 9% slower on the ancient BAM, 6% faster on the modern BAM, and within 8% on every CRAM. The whole benchmark was run twice, and one cell moved by 18% between the two runs (noodles, modern BAM, 2 workers: 0.41 s, then 0.49 s). Differences below that size should not be read as a ranking.
2. **Decompression threads stop helping after two.** Both libraries reach their best BAM time with two workers and gain nothing from eight. Once decompression is off the main thread, handling the records on one thread is the limit. rust-htslib shows the same ceiling on CRAM: 0.67 s with 4, 8 or 16 workers. The architecture in PLAN.md section 8 already assumes that record handling runs in a worker pool; this is the measurement behind it.
3. **noodles needs our own pool for CRAM, and the pool works.** The built-in CRAM reader of noodles decodes on the calling thread only. The spike adds `cram_records_parallel` in `spike-noodles.rs`: one thread reads whole containers with `Reader::read_container`, the workers decode them with `Container::slices`, `Slice::decode_blocks` and `Slice::records` and count into their own sink, and the sinks are added up at the end. The sums are identical to the single-threaded ones. Because the workers also do the per-record work, this design does not hit the ceiling of point 2.

Scaling of the pool on the modern CRAM 3.1 file:

| Workers | 1 | 2 | 4 | 6 | 8 | 12 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| noodles with pool, seconds | 1.97 | 1.46 | 0.80 | 0.40 | 0.35 | 0.29 | 0.26 |
| rust-htslib, seconds | 1.43 | 0.76 | 0.67 | 0.67 | 0.67 | 0.67 | 0.68 |

The pool is slower than rust-htslib at two and four workers and its timings there vary by up to 31% between runs, while CPU time rises by half. The cause was not investigated. A likely one is that macOS moves threads of a lightly threaded process to the efficiency cores, but that is a guess. The pool is a prototype: it hands over containers through a mutex-guarded channel and was not tuned. Settling this is part of M2-05, on Linux as well.

### Memory

Peak resident memory, from hyperfine:

| Input | rust-htslib | noodles |
| --- | --- | --- |
| BAM, any worker count | 3 to 6 MB | 3 to 16 MB |
| CRAM 3.0 and 3.1, one thread | 23 to 32 MB | 36 to 42 MB |
| CRAM 3.0 and 3.1, 8 workers | 172 to 277 MB | 138 to 143 MB |
| CRAM 3.1 `archive`, one thread | 604 MB | 1,141 MB |
| CRAM 3.1 `archive`, 8 workers | 1,568 MB | 1,585 MB |

The `archive` profile packs about 100,000 reads into a container, ten times the default, and a container is decoded as a whole. The plan's target of less than 1 GB peak memory therefore cannot hold for such files with several workers, in either library. The target needs a stated exception for CRAM files with large containers, or the pool must limit how many containers are decoded at once.

### Build and packaging

| | noodles | rust-htslib |
| --- | --- | --- |
| Needs at build time | Rust, a C compiler for libdeflate | Rust, a C compiler for htslib and its compression libraries, libclang for bindgen |
| Crates in the dependency tree | 61 | 104 |
| htslib version | Not applicable | 1.19.1, fixed by the hts-sys release |
| Size of the spike binary | 1.36 MB | 1.19 MB |
| Reference lookup for CRAM | Explicit only | `REF_PATH`, `REF_CACHE`, the `UR` header field, the EBI server (with the `curl` feature) |
| Interface stability | Before 1.0; breaking releases are frequent | 1.0 |

rust-htslib can also link a system htslib, which would give a current version. That was not tried, because it gives up the self-contained static binary the plan asks for.

## Consequences

- **`RecordSource` hides noodles.** No noodles type appears in the public interface of `damageprofiler-core`. This keeps the decision reversible and contains interface changes of a library that has not reached 1.0.
- **The noodles version is pinned exactly** and raised deliberately. An upgrade has to pass the golden files and the CRAM comparison below.
- **The minimum supported Rust version follows noodles.** noodles 0.122 needs Rust 1.91, so the project's minimum went from 1.85 to 1.91 when the library was first used (M1-02). The spike was built with the stable toolchain and did not show this.
- **Mismatches in CRAM input come from the reference**, never from a regenerated MD tag. If a CRAM file stores MD, the rule "MD is used when present" applies as for BAM.
- **A missing mapping quality on an unmapped read is not an error** and is not written back as 255 where the input had 0. This matters once `score`, `rescale` and `trim` write records (M6-01).
- **CRAM needs `--reference`** unless the file embeds its reference or was written without one. A missing reference and a checksum mismatch both end with exit code 2 and a message that names the option. Looking up the `UR` path, `REF_PATH` or `REF_CACHE` as htslib does is left out for now; it can be added in M2-05 if users ask for it.
- **Threading is ours to build.** BAM: the multithreaded BGZF reader of noodles feeding a record worker pool (M2-01). CRAM: the container pool from this spike, rewritten properly (M2-05).
- **The memory target gets an exception or a limit** for CRAM files with large containers (M2-05, M7).
- **The comparison in `correctness.sh` becomes a test** in M2-05, on the small `ancient21` files, with samtools as the reference decoder.

## Not measured

- Linux, on x86_64 or aarch64. CI builds there, but no timing was done. Benchmarks on the target machine are M7.
- A cold page cache, and storage slower than a local SSD.
- SAM text input and BGZF-compressed FASTA.
- LZMA blocks in CRAM, CRAM 2.x, and containers with more than one slice.
- CRAM files written by anything other than samtools 1.25: htsjdk and Picard, older samtools, noodles itself.
- Writing BAM and CRAM, which `score`, `rescale` and `trim` need (M6-01).
- Long reads.
- rust-htslib against a newer htslib than the bundled 1.19.1.
- Compile times.

## When to revisit

- A CRAM file that samtools decodes and noodles rejects or decodes differently, and that is not fixed upstream in reasonable time.
- noodles stops being maintained.
- The record pool cannot reach the performance targets because of decoding cost inside noodles.

In each case the first step is a second `RecordSource` backed by rust-htslib behind a Cargo feature, not a replacement.

## What became of it in M2-05

[Decision 0005](0005-cram.md) has the evidence. In short, on the points above that were left open:

- **Files of other writers** were tested: four older versions of samtools, three of Picard, scramble and cramtools. They brought up two cases of the first trigger, files that samtools decodes and noodles 0.122 decodes wrongly or panics on: reads that reach beyond the end of their reference sequence in files of htsjdk, and slices of old htsjdk whose positions count from −1. Both are worked around in this tool. Neither has been reported to noodles yet.
- **LZMA blocks and containers with several slices** are among the fixtures and are read. **CRAM 2.1** is refused with exit code 3.
- **The comparison of `correctness.sh`** became `tests/cram_reads_fixtures.rs`. It compares with the SAM file that each CRAM file was written from and not with the output of samtools, so that it needs no samtools to run.
- **The reference** is given with `-r` and looked up nowhere else, as decided here.
- **The memory target** got its exception and no limit: memory grows with the size of the containers times the number of threads.

## Reproduce

Needs Rust, samtools 1.25, hyperfine 2 and about 2 GB of disk. From the repository root:

```sh
spikes/io-library/prepare.sh                          # download, verify, derive BAM and CRAM files
cargo build --release --manifest-path spikes/io-library/Cargo.toml
spikes/io-library/correctness.sh                      # results/correctness.tsv
spikes/io-library/codecs.sh                           # results/codecs.tsv
spikes/io-library/bench.sh                            # results/*.json, about 15 minutes
python3 spikes/io-library/summarise.py                # results/throughput.tsv
```

The spike is not a member of the workspace and has its own lock file, so its dependencies never constrain the real crates. It stays in the repository as the record of this decision and is not maintained beyond that.
