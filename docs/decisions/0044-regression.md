# 0044: Each pull request is timed against its base

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M7-07 |
| Question | How CI notices that a change made the program slower |
| Code | [`xtask/src/regression.rs`](../../xtask/src/regression.rs), job `speed` in [`ci.yml`](../../.github/workflows/ci.yml) |

## Decided

- **Both programs run in the same job.** The job builds the base and the pull request, and runs them by turns on one machine and one input. The alternative was a stored time and a nightly run. CI machines differ from one job to the next, so a stored time would need a wide margin, and a nightly run finds a slow change only after it is merged.
- **Processor time, not wall time.** Other jobs on the machine lengthen wall time more.
- **The least of five runs each.** Other work can only make a run longer.
- **Over 10 % more fails**, for processor time and for peak memory; memory has 2 MiB on top. A command that looks worse is run again, up to 15 times in all, before it counts.
- **Eight commands**: `legacy`, `profile` with one and four threads and with the tables of mapDamage and PMDtools, `score`, `rescale` and `trim`. The input is the 2,000 reads of `tests/fixtures/simulated.sam`, 500 times over. It needs no download.
- **It runs only if the program can have changed**: `crates`, the Cargo files, or the check itself.

If a change is slower for a good reason, the job stays red, and whoever merges decides.

## Tried

On an Apple M3 Max, in about a minute each:

| Changed program | Largest difference | Result |
| --- | ---: | --- |
| The same as the base | +3 % | Passes |
| With an idle loop of about 40 ns for each read | +15 % | Fails: `profile` with one and with four threads |

## What it does not find

- **Slow changes that add up**, each below 10 %. The benchmark in [docs/benchmarks.md](../benchmarks.md) is for that, and is run by hand.
- **Costs that these reads do not have**: large references, many reference sequences, CRAM, long reads, plots.
