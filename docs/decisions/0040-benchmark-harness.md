# 0040: How the benchmark is timed

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M7-02 |
| Question | How `cargo xtask bench run` measures a command, and what it keeps |
| Code | [`xtask/src/bench/measure.rs`](../../xtask/src/bench/measure.rs) |

## Decided

- **hyperfine 2 measures**: wall time, processor time and peak memory of every run. It starts `bash` with the lines of the manifest, so every figure holds the few milliseconds that `bash` takes to start.
- **The first run of a command decides how often it is repeated.** It also warms the page cache.

| First run | Runs that count |
| --- | --- |
| Under 10 minutes | Five more |
| 10 to 30 minutes | Three more |
| 30 to 90 minutes | The first run itself |
| Over 90 minutes | None: it is stopped, and reported as such |

- **This is less than the plan had**, which was three runs beyond 30 minutes. With 94.8 million reads some originals need hours for one run, and such a run varies little in proportion.
- **`prepare` is timed by itself**, so figures can be given with and without it. `given` is not timed.
- **A command that fails is a result**, with its exit code and its last words.
- **Every run is kept**, one line of JSON for each command, input and number of threads, in `benchmarks/results/measurements.jsonl`. A command that has a line is not measured again unless asked, so a long series can be interrupted.
- **`machine.json` says what it ran on**, without serial number, host or user. Results of two machines are not mixed: the harness stops.
- **The load of the machine** in the minute before is kept with each measurement.

## Limits

- Peak memory is that of the largest process. In a pipe the others are not added; for PMDtools those are two of samtools.
- Peak memory was compared with `/usr/bin/time -l` for `legacy` on `hg00096-chr20`: 6.0 MiB by both.
- The time limit counts for all repeats together, ninety minutes for each.
- The harness reads the machine with programs of macOS. On Linux it does not run yet (OP-14).
