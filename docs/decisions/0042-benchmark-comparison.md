# 0042: No time without a comparison

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M7-04 |
| Question | How the benchmark makes sure that both tools did the same job |
| Code | [`xtask/src/bench/compare.rs`](../../xtask/src/bench/compare.rs) |
| Result | [`benchmarks/results/comparisons.jsonl`](../../benchmarks/results/comparisons.jsonl), shown in [docs/benchmarks.md](../benchmarks.md) |

## Decided

- **Every original is compared with its counterpart** right after it was timed, on the files of the last run. Each comparison gives one number, which is 0 if both are the same.
- **The manifest says how large the number may be**, in `allow`. Without it, nothing may differ.
- **The report shows no time for a command that differs more, or that was not compared.** It says why instead.

| Check | What the number is |
| --- | --- |
| `damageprofiler`, `damageprofiler049`, `mapdamage`, `pmdtools` | Files that differ |
| `frequencies` | Largest difference of a frequency, C>T at the 5′ end and G>A at the 3′ end |
| `reads`, `reads-without-qualities` | Share of the reads that differ |
| `count` | Share of the reads that are missing |
| `fit` | Largest difference of an estimate; `lambda` is shown and does not count, because it is no frequency |
| `scores` | 1 minus the correlation |

- **Timed files have up to 10 million reads.** Some originals need hours for the 94.8 million of Motala12.
