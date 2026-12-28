# 0034: The PMD score

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M6-02 |
| Question | How `score` computes the PMD score, what `--compat pmdtools-0.60` reproduces, and what is written |
| Code | [`pmd.rs`](../../crates/damageprofiler-core/src/pmd.rs) computes, [`score.rs`](../../crates/damageprofiler-core/src/score.rs) runs the pass, [`score.rs`](../../crates/damageprofiler-rs/src/score.rs) is the command |

## Decided

- **The formula is PMDtools'**, with its constants: damage 0.3 * 0.7^k + 0.01 against 0.001 everywhere, a polymorphism of 0.001, a third of the error probability. PMDtools multiplies probabilities; here logarithms are added, so a long read has a score.
- **The bases are those of `profile`:** its positions, its CpG context from the reference, its pairing of read and reference. For a double-stranded library without treatment this gives PMDtools' scores except for the reads that PMDtools pairs wrongly.
- **`--compat pmdtools-0.60` reproduces the slips** (D-28 to D-32, D-45 to D-50), so that numbers made with PMDtools can be made again. It reads the `MD` tags only, as PMDtools does; for reads without one, `samtools calmd` comes first.
- **A single-stranded library has one term for each `C`.** PMDtools' `--ss` counts each twice (D-49).
- **The tag is `DS:Z:`** with three decimals as Python rounds them, so that what reads PMDtools' output reads this.
- **Without a threshold every read is written**, those without a score too, untagged. With one, a read without a score is left out. The table always has every read.
- **Each read is scored by itself**, also a read of a pair, as in PMDtools. The 3' end of a read that was not merged is then taken for an end of the molecule.
- **A mapped read without an `MD` tag ends the run** when no reference was given, as in `profile`.

## Not here

- Options for the constants of the model (PMDtools' `--PMDpparam` and others).
- The read filters and `--regions` of `profile`. In a command that writes reads it would have to be said whether a read that is left out is dropped or passed on; `samtools view` does the first.
- Options of PMDtools that do something else than score, such as `--basic`, `--terminal` and `--perc_identity`.

## Checked

- **Recorded PMDtools.** 121 reads, one or a few for each property, in all six modes of library and treatment, with a lowest base quality and with thresholds, and three older cases: with `--compat` the lines of SAM are the same.
- **PMDtools on real data.** The script of the container, run on 64,654 reads of `jk2782-mammoth-mt`, `jk2067-downsampled` and a quarter of `jk2134-ena` in all six modes: with `--compat` every score is the same. Without it, those of double-stranded libraries without treatment are the same as well; with a treatment 3.6 to 6.0% of the reads differ in the last two of the three data sets and 2.2% in the first, by D-28 to D-30.
- **pmdshodh 0.4.2** on 3,002 synthetic reads: the same scores and numbers of bases in all modes but UDG-half of single-stranded libraries (D-50). On the reads recorded, a `C` before a deletion differs too (D-37).
- **Speed:** 2.9 million reads of 100 bases (`HG00096.chrom20`, 318 MB) on an Apple M3 Max: 3.9 s for the table and 12.6 s with the reads written as BAM on one thread, of which `samtools view -b` needs 7.9 s; 2.3 s with eight threads, 1.8 s since [decision 0037](0037-one-pass.md). Half of the threads pack BAM.
- **Platforms:** `cargo xtask determinism` gives the same on arm64 and x86-64 (5,195 runs).
- **Planted mistakes:** 34 of 35 are caught by the tests. The other one gives all threads to scoring and none to packing BAM, which changes the speed only.
