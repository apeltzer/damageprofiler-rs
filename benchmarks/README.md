# Benchmarks

So far this directory holds one benchmark, the small one: `damageprofiler-rs` and DamageProfiler 1.1 on two files. It exists so that a change that makes this tool slower is noticed when it is made. The comparison with every tool on every kind of data is a later work package (M7 in [PLAN.md](../PLAN.md)) and will be reported in `docs/benchmarks.md`.

| File | What it is |
| --- | --- |
| [small.toml](small.toml) | Inputs, commands, and where the native build of DamageProfiler 1.1 comes from |
| [small-history.tsv](small-history.tsv) | Every recorded measurement, one row per command and input |
| [small-latest.md](small-latest.md) | The latest record as a table, with machine and commands |

## What is measured

Each command runs on each input eleven times under [hyperfine](https://github.com/sharkdp/hyperfine) 2: one warm-up run, then ten timed runs. Wall time, user and system CPU time and the peak resident memory are taken from hyperfine; memory is checked with one more run under `/usr/bin/time -l`. The output folder is removed before every run. Commands run one at a time, started directly, without a shell, and the input is in the page cache.

| Command | What runs |
| --- | --- |
| `damageprofiler-1.1` | `java -Xms512m -Xmx1g -jar DamageProfiler-1.1-java11.jar -i <input> -o <out>`, the heap settings of the Bioconda package |
| `legacy` | `damageprofiler-rs legacy -i <input> -o <out>` |
| `profile` | `damageprofiler-rs profile -i <input> -o <out>` |

After the timing, the output folder of `legacy` is compared with that of DamageProfiler 1.1, file by file. If they differ, the benchmark stops and nothing is recorded: a time for a wrong result is not a result.

## What the numbers do and do not say

- **DamageProfiler 1.1 does more work.** It always draws its plots and writes a log; `legacy` writes the nine text files and `dmgprof.json` and has no plots until M3. The Java tool's time therefore includes work that `legacy` does not do yet, and the start of the JVM. The two inputs differ in size by a factor of 23 in reads, so that this fixed part can be told from the counting.
- **The Java runtime is not the container's.** The tool is timed natively, because the pinned container is built for amd64 and would run under emulation on this machine. The jar is the same file as in the container, checked by its SHA-256. The runtime is the Temurin build of Java 11 for macOS on Apple silicon; the container has OpenJDK 11.0.9.1 for Linux. The start of the Python wrapper that Bioconda puts around the jar is not included.
- **One machine.** All records so far come from one Apple M3 Max with 16 cores and 64 GB running macOS. There is no Linux timing. Rows from different machines are never compared with each other.
- **One thread.** `damageprofiler-rs` uses one thread so far. The JVM also runs threads for garbage collection and compilation, so its CPU time can be above its wall time; both are in the table.

## Running it

```sh
cargo xtask data fetch jk2067 hg00096-chr20
cargo xtask bench                      # measure, print the table, compare with the last record
cargo xtask bench --check              # the same, and fail if this tool got more than 10 % slower
cargo xtask bench --record             # the same, and append to small-history.tsv
cargo xtask bench --without-original   # only this tool; needs no Java
```

It needs hyperfine 2 on the `PATH`. The Java runtime and the jar are downloaded into `data/cache/tools` on first use and verified against the checksums in `small.toml`. A runtime is pinned for macOS on Apple silicon only; elsewhere, give one with `--java /path/to/java`.

A record is a statement about a commit, so record from a clean working tree. The commit is written into each row, with `+changes` when files were modified.
