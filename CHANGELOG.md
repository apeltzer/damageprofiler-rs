# Changelog

All notable changes to this project are recorded here. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Added

- Project plan, research notes on the original tools, credits and contribution guide.
- Cargo workspace with the `damageprofiler-core` library, the `damageprofiler-rs` binary and the `xtask` developer tool.
- Reference-tool harness: `cargo xtask golden` runs the original tools from containers pinned by digest and stores their output with a provenance record. 60 cases cover DamageProfiler 1.1 and its Java runtime, mapDamage 2.2.3 and PMDtools 0.60.
- Decision record for the HTS library: noodles, after a spike that compared it with rust-htslib on BAM throughput and CRAM 3.0/3.1 correctness. The spike and its results are in `spikes/io-library`.
- Test-data manifest `data/datasets.toml` with 19 datasets, among them the five samples of the DamageProfiler paper's benchmark, and `cargo xtask data` to list, validate, download and verify them.
- Record model and alignment walker in `damageprofiler-core`: a format-independent `Record`, and two position conventions behind the `AlignmentView` trait. `Dp11View` reproduces how DamageProfiler 1.1 pairs read and reference characters and is tested against the Java tool's stored output; `NativeView` counts positions from the molecule ends, reports soft clips and deletions as columns of their own and marks CpG context.
- Reading input in `damageprofiler-core`: SAM and BAM through noodles, recognised by content; reference bases from the `MD` tag by htsjdk's rules or from an indexed FASTA, read one sequence at a time. A FASTA without a `.fai` file is indexed in memory. Tested against DamageProfiler 1.1 on unusual and malformed `MD` tags, soft-masked and ambiguous reference bases, and BAM copies of the fixtures.
- Counting in `damageprofiler-core`: a tensor of reference symbol against read symbol by end, strand and position, with CpG context for reference C and G, and histograms of read length, edit distance and soft-clipped bases. All counters are integers and merge by addition, so the result does not depend on how reads are split between threads. The counters reproduce the tables of DamageProfiler 1.1 on every fixture.
- Java number formatting in `damageprofiler-core`: `Double.toString`, `String.format("%.6f")` and `BigDecimal.valueOf().toPlainString()` as OpenJDK 11 prints them, which is not always with the shortest digits. The rules were worked out from the JDK's output. 6,327 values with the output of the Java runtime in the DamageProfiler container are kept as a test; a one-off comparison of five million values found no difference.
- Summary statistics of read lengths in `damageprofiler-core`: mean, median and standard deviation from the length histograms with integer sums, and the values DamageProfiler 1.1 writes to `dmgprof.json`, which count every length once too often and depend on the order of the Java tool's hash maps. The second kind equals the Java tool's output to the last digit on 14 fixtures and on 621 recorded length distributions.
- Legacy output in `damageprofiler-core`: the nine text files and `dmgprof.json` of DamageProfiler 1.1, written from the counters. They equal the Java tool's files byte for byte in the 19 recorded cases that produce tables, including the Java tool's missing tab in `misincorporation.txt`, its zero counts and hash-map row order in `editDistance.txt`, and Gson's escaping of the sample name.
- The `legacy` command: the command line of DamageProfiler 1.1, flag for flag, with `-s` and `-sf` writing one folder per reference name and `-only_merged` keeping reads named `M_*`. The program also runs as `legacy` when it is started under the name `damageprofiler`. For the 28 recorded runs in which the Java tool writes its tables, the output folders are the same file for file and byte for byte, apart from the log and the plots, which are not written yet. Where the Java tool stops on zero reads, on a reference name that contains `ref` or on a FASTA without an index, the command writes its files; a missing input file is an error with exit code 2.
- The `profile` command: one pass with this tool's own rules, writing `counts.tsv`, `frequencies.tsv`, `lengths.tsv`, `edit_distance.tsv`, `composition.tsv` and the summary `damageprofiler-rs.json`. Duplicates and secondary, supplementary and QC-fail reads are left out; soft-clipped bases shift positions and are not counted; insertions and deletions are counted; reference `C` and `G` are split by CpG context. `--window` sets the number of positions per end. The files are described in `docs/profile-output.md`. Where the rules agree with DamageProfiler 1.1, the numbers equal the Java tool's.
- `legacy --compat fixed`: the files of DamageProfiler 1.1 with the defects of its writers corrected, which are the zero counts in `editDistance.txt`, the missing tab in `misincorporation.txt`, and mean, median and standard deviation in `dmgprof.json`.
- Inputs with little or nothing in them: a file with only a header, with only unmapped reads, with a single read, or with reads shorter than the window gives complete, readable output from both commands and exit code 0. A file without a single byte is an input error.
- `docs/deviations.md`: every difference from DamageProfiler 1.1, D-01 to D-19, with the recorded run that shows it and what each command does instead.
- Command-line skeleton: `report`, `fit`, `score`, `rescale` and `trim` are declared and exit with code 3 until they are implemented.

### Changed

- The minimum supported Rust version is 1.91, which noodles 0.122 requires.
- Licence changed from MIT to GPL-3.0-or-later before any code was written, because the project reimplements GPL-3.0 tools in detail.
