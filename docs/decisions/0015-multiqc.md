# 0015: MultiQC, unchanged for `legacy`, and a proposal for `profile`

| | |
| --- | --- |
| Status | Accepted on 2026-12-20. Submitted on 2026-12-30: [MultiQC #3893](https://github.com/MultiQC/MultiQC/pull/3893), with test data in [test-data #426](https://github.com/MultiQC/test-data/pull/426) |
| Issue | M3-07 |
| Question | [PLAN.md](../../PLAN.md), milestone M3: "Confirm the existing MultiQC module works unchanged; propose native-JSON support upstream". OP-16: "Extend the existing module to accept `tool_name: damageprofiler-rs`, as was done for dedup-rs" |
| Code | [MultiQC #3893](https://github.com/MultiQC/MultiQC/pull/3893); the MultiQC step of [`xtask/src/differential.rs`](../../xtask/src/differential.rs) |
| Evidence | [`tests/differential/record.md`](../../tests/differential/record.md); the tests inside the patch; the runs below |

## What works today

- **`legacy` output is read by MultiQC's DamageProfiler module as it is.** Since M1-11, `cargo xtask differential` runs MultiQC 1.35, pinned in `reference-tools/manifest.toml`, on the output of DamageProfiler 1.1 and of `legacy` for every run on real data without a registered deviation. It requires the entries of `multiqc_data.json` to be equal, apart from the time of the run: general statistics, the data of every plot, the saved raw data and the list of sources. They are equal for every run in the record. The `dmgprof.json` of `legacy` is byte for byte the Java tool's, so MultiQC lists it as DamageProfiler 1.1, the version the file names.
- **MultiQC's mapDamage module also reads the `legacy` folders**, as it reads the Java tool's: it matches `5pCtoT_freq.txt`, `3pGtoA_freq.txt` and `lgdistribution.txt` anywhere and shows each folder a second time, under the folder's name. This is the double report of nf-core/eager #1179. It is the same for both tools and is part of the comparison above.
- **MultiQC finds nothing in `profile` folders.** MultiQC 1.35 on the `profile` output of `JK2067.bam` and `JK2782.mapped.bam` reports "No analysis results found". None of its modules mistakes `counts.tsv`, `lengths.tsv`, `damageprofiler-rs.json` or the other files for its own, so `profile` output in a results folder changes no MultiQC report.

## Decision

- **Support for `profile` goes into the existing DamageProfiler module**, not into a new module, as with dedup-rs (MultiQC #3815). The plots and the General Statistics columns are those of DamageProfiler, so samples of both tools appear side by side and pipelines keep their MultiQC configuration.
- **The change**, as first written against MultiQC main at 6dfee3f4c791:
  - The search key `damageprofiler` gets a second pattern: a `.json` file with `"tool_name": "damageprofiler-rs"` in its first five lines. `profile` writes that key on the second line.
  - Such a file is read by a new method of the module. It takes the numbers of all reads, the first entry of `strata`:
    - the `C>T` curve at the 5' end and the `G>A` curve at the 3' end;
    - the lengths of the `+` and `-` strands;
    - mean, median and standard deviation of the length.

    These fill the same five structures as a `dmgprof.json`.
  - The sample is named after the file name of the input, as DamageProfiler names it, so a pipeline that changes tools keeps its sample names. A run on standard input is named after the folder of its summary file.
  - The version is listed as damageprofiler-rs, with its licence and without DamageProfiler's DOI, as dedup-rs is listed apart from DeDup.
  - A frequency is `null` where no read had the reference base at that position. The two plots leave such a position out; without that, a run without reads stops the module. MultiQC's General Statistics already skip a `null`, so that code is unchanged.
  - A summary file of a format other than 1.x is skipped with a warning.
- **Only all reads.** The groups of `--by` would each need a sample name and would multiply the samples of a report. They can follow if someone asks for them.
- **The patch was kept in this repository until damageprofiler-rs had a release.** MultiQC lists the version it reads, and a module for a tool without a release would point users at version 0.0.0. When a release exists, the fixtures of the test should be made again with it, and the patch rebased onto MultiQC main. Then it can be submitted as a pull request. Submitting it is left to the maintainer.
- **Not changed: the metadata of `legacy`'s `dmgprof.json`.** It names DamageProfiler 1.1, also with `--compat fixed` (PLAN, open since M1-08). Naming damageprofiler-rs there would break the byte-for-byte equality of the default mode. In fixed mode it would need a matching change to MultiQC, which reads only `metadata.version`.

## How the proposal was tested

The patch was applied to MultiQC main at 6dfee3f4c791 and installed with its development extras in the `python:3.12` container. These pass there:

- the tests of the patch and those of the DeDup module (11);
- `ruff check` and `ruff format --check` on the module;
- `mypy multiqc`;
- `.github/workflows/code_checks.py`.

`mypy` on the module file by name reports ten errors. The module without the patch has the same ten.

- **Tests in the patch** (7):
  - **The reports:** a real `dmgprof.json` of DamageProfiler 1.1 on `basic.sam`, a real `damageprofiler-rs.json` of `profile` on the same reads, and both together. Each is checked for its curves, lengths, length statistics and listed version.
  - **Special cases:**
    - a report without reads, in which every frequency and the length are `null`;
    - a run on standard input;
    - format 2.0, which is skipped;
    - the JSON file of another tool, which is ignored.

  The `profile` reports are cut down to the keys that the module reads.
- **Planted mistakes:** seven planted. Six fail a test:
  - versions listed as DamageProfiler
  - no dispatch on `tool_name`
  - standard input named after the file
  - format 2 accepted
  - the 3' curve taken from the 5' end
  - the 5' plot multiplying a `null`

  The seventh, a `null` passed to the General Statistics, changed nothing in the rendered report. That code was taken out of the patch.
- **`multiqc --strict` on real output**, with the patched module, gives no warning and no error on each of these:
  - the `profile` folders of `JK2067.bam` and `JK2782.mapped.bam`, which show two samples, listed as damageprofiler-rs;
  - the `legacy` folders of the same files, which are listed as DamageProfiler 1.1 as before;
  - `profile` of a file without reads beside one with reads.

  The first two bases of the damage at both ends agree between the two commands to the fourth decimal (JK2067: 1.0386 % `C>T` and 1.2873 % `G>A` at the first base in both). The length columns follow each command's rules: `profile` measures molecule lengths, and DamageProfiler 1.1's statistics count each length once too often (D-03).

## Not done

- **A test in this repository's CI** that runs the patch. MultiQC main changes, and the patch would have to follow it. The summary file's format 1.0 is fixed by its schema, and every key the patch reads is part of it.
- **The groups of `--by`** as samples, see above.

## As submitted

The change was made again for version 1.0.0 and MultiQC main at bc2459c7, and the patch was removed from this repository. It differs from the one above in three points:

- **Single-stranded libraries show C>T at the 3' end**, in a plot and a column of their own. The first version always took G>A. For the single-stranded sample I20653, that would have shown 0.4 % where the damage is 10.5 %.
- **The tests read real output**, which is in MultiQC's repository for test data, as its rules now ask: two mammoth captures, one of them also from standard input, a share of I20653, and a file without reads.
- **A summary file without an expected key stops the module** instead of being skipped with a warning, also by MultiQC's rules.
