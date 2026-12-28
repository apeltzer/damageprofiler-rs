# 0038: Comparing reads with PMDtools, pmdshodh, bamUtil and pmd-mask

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M6-06, and the open part of M4-10 |
| Question | How `score` and `trim` are held against the original tools on real data, again and again |
| Code | [`xtask/src/differential.rs`](../../xtask/src/differential.rs), [`tests/validation/pmd-mask`](../../tests/validation/pmd-mask/run.sh) |
| Evidence | [`tests/differential/record.md`](../../tests/differential/record.md), [`results.tsv`](../../tests/validation/pmd-mask/results.tsv) |

## Decided

- **`cargo xtask differential` compares reads too.** M6-02 and M6-04 compared more reads, but once and by hand. Now 19 runs repeat it every night, with the pinned containers.
- **What is compared:** of reads every field and every tag, in any order of the tags; of scores three decimals, as they are written, and the number of bases they come from. The header is left out.
- **A run that differs has to say by which deviation**, and fails when nothing differs. The record says how many reads differ.
- **Both rule sets are run:** `--compat` against PMDtools and bamUtil, and this tool's own rules against pmdshodh and PMDtools.
- **pmd-mask is a script of its own.** It has no container, so the script builds it from a fixed commit. It does not run in CI.
- **`rescale` is not here.** The issue does not name it, and mapDamage was compared in [M6-03](0035-rescale.md).

## Found

- **bamUtil:** the same reads in all five runs.
- **PMDtools:** the same reads and scores in all five runs with `--compat`, and by this tool's own rules in the one on a library without UDG. After full UDG, 7,839 of 125,285 reads have another score by the rules of this tool (D-28, D-30).
- **pmdshodh:** three of seven runs are the same. Two differ in 83 of 125,285 reads next to insertions and deletions (D-37), which a separate calculation of the number of bases by both rules confirmed for all 1,670 such reads of `jk2067`, one in the two reads with hard clips (D-64, new), and one in 43,512 of 201,983 reads: after UDG-half in a single-stranded library, pmdshodh leaves out the last base (D-65, new). It refuses a file with an `MD` tag that does not fit its read, so `jk2134` is compared on the reads with matches only.
- **pmd-mask swaps the lengths of the two ends on the reverse strand** (D-66), which [decision 0036](0036-trim.md) had from its source. With the lengths swapped back, all 10,876 comparisons of reads without insertions or deletions are the same. It also misses bases in reads with insertions (D-67).
- **pmd-mask makes the same of both tables:** the `misincorporation.txt` of mapDamage and of `profile --emit mapdamage-2.2.3` give the same lengths and the same reads, in eight runs.

## Not covered

- No single-stranded library is among the data. There the options only choose the formula.
- pmd-mask was run on two mitochondrial captures of mammoth, with one reference sequence each.
