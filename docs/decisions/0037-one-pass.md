# 0037: Profile and scores in one pass

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M6-05 |
| Question | Which command profiles, scores and writes in one pass, and which reads each part sees |
| Code | `count_and_score` in [`profile.rs`](../../crates/damageprofiler-core/src/profile.rs), `score_beside` in [`score.rs`](../../crates/damageprofiler-core/src/score.rs), `run_beside` in [`pass.rs`](../../crates/damageprofiler-core/src/pass.rs) |

## Decided

- **Options of `profile`, not a new command.** They have the names of those of `score` with `score` in front, since `--output-format` or `--no-tag` alone would be unclear there.
- **The rule is that nothing changes:** both parts give the files that `profile` and `score` give when run one after the other. All other decisions follow from it.
- **Every read is scored and written**, whatever is counted. A file of reads that silently lacks the duplicates or the reads outside a region would be a trap. So the index is not used, and `--max-reads` is refused.
- **All chosen reads are counted, not only those above the threshold.** Reads chosen by their damage show more of it, and such a profile should be asked for, by a second run on the file.
- **`--library`, `--treatment` and `--min-baseq` hold for both parts.** `--mask-bed` is for the counts only, since `score` has no mask.
- **No `--compat` for the scores.** PMDtools' rules take the bases from the `MD` tags alone, so little would be shared.
- **A file of the profile cannot be the file for the scores.** It would be written over at the end.

## Threads

The threads that do not pack the output were divided between unpacking and working as for `profile`. Scoring does about three times as much with a read, so with eight threads two unpacked where one was enough. The estimate of [decision 0007](0007-speed.md) is now weighted by that factor for `score` and for the one pass. For `trim` and `rescale` the same change made runs 0.06 to 0.09 s slower with eight threads, so they stay as they were.

## Not here

- `rescale` and `trim` in the same pass. `rescale` needs the table that `fit` makes from the finished profile, and `trim` with `--profile` needs the finished profile too, so both need a second pass. Fixed lengths for `trim` would not, but the scores and tags would then be those of other reads than the ones written.
- Looking up the reference bases once for both parts. Each does it for itself, which keeps them independent.

## Checked

- **One pass against two runs:** every fixture (SAM, BAM, CRAM) with and without each of four references, on 1, 2 and 5 threads, with four sets of options (`tests/one_pass.rs`); and eight real files with 3,295,890 records. The files of the profile, the table and the reads are the same, and so is what is said on standard error on the fixtures. Where one of the two runs ends with an error, the one pass ends with it too.
- **Speed:** 2.9 million reads of 100 bases (`HG00096.chrom20`, 318 MB of BAM) on an Apple M3 Max, seconds, the best of two or three runs:

  | | `profile` | `score` | Both | One pass |
  | --- | --- | --- | --- | --- |
  | Table, 1 thread | 1.86 | 3.87 | 5.73 | 4.65 |
  | Table, 8 threads | 0.28 | 0.55 | 0.83 | 0.70 |
  | Reads as BAM, 1 thread | 1.86 | 10.90 | 12.76 | 11.65 |
  | Reads as BAM, 8 threads | 0.28 | 1.75 | 2.03 | 1.78 |

  Reading and unpacking the input once is what is saved, so it is most where little is written. With eight threads and the old division, one pass took 2.83 s and was slower than two runs.
- **Planted mistakes:** 40. 32 were caught at once and 6 after tests were added; the other two change the speed only.
- **Platforms:** `cargo xtask determinism` gives the same on arm64 and x86-64 (8,855 runs).
