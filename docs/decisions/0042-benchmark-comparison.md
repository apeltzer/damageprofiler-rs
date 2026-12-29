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
| `damageprofiler`, `damageprofiler049`, `mapdamage` | Files that differ |
| `pmdtools` | Largest difference of a frequency in the table of `--deamination` |
| `frequencies` | Largest difference of a frequency, C>T at the 5′ end and G>A at the 3′ end |
| `reads`, `reads-without-qualities` | Share of the reads that differ |
| `count` | Share of the reads that are missing |
| `fit` | Largest difference of an estimate; `lambda` is shown and does not count, because it is no frequency |
| `scores` | 1 minus the correlation |

- **Every tool is timed on files of up to 3 million reads.** PMDtools needs about 20 minutes for 10 million. The files of 10 million reads are for the series on size and threads.

## What the comparisons found

- **All 107 comparisons are within what the manifest allows.** Of these, DamageProfiler, mapDamage's tables and rescaled reads, the filters of PMDtools and pmdshodh, and bamUtil gave no difference at all.
- **The first comparison on HG00096 failed, rightly.** `profile` counts the two reads of an unmerged pair as the ends of one fragment; pmdshodh and metaDMG count each read as a molecule. G>A at the last base was 0.0404 against 0.0026. The benchmark now runs `profile --pairs reads`, which is within 0.0002 of both.
- **bam2prof does a third thing with pairs**: it takes the 5′ end from the first read and the 3′ end from the second only. It is allowed 0.005 and differs by 0.0029 on HG00096; on merged reads it is the same.
- **pmd-mask is compared by the number of reads only**, because the lengths it masks differ (D-66, D-67).
- **On the small file of `bench try`, `t4-mapdamage` differs**, and stays so in [`benchmarks/trial.md`](../../benchmarks/trial.md): 4,233 reads do not determine `delta_s`, for which mapDamage gives a 95 % interval of 0.03 to 0.57. On the timed files the estimates are within 0.007.
- **`profile` on CRAM is not timed without a reference.** The CRAM file stores its reads as differences from the reference, so the command needs `-r`; `legacy` and `profile --emit mapdamage-2.2.3` have it and are timed.
