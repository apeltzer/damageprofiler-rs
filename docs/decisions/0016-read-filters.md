# 0016: Read filters of `profile`

| | |
| --- | --- |
| Status | Accepted on 2026-12-20 |
| Issue | M4-01 |
| Question | [PLAN.md](../../PLAN.md), section 7: the read filters `--min-mapq`, `--min-baseq`, `--min-length`, `--max-length`, `--exclude-flags`, `--require-flags` and `--only-merged`. OP-08: which flags are left out unless told otherwise |
| Code | [`filter.rs`](../../crates/damageprofiler-core/src/filter.rs); its use in [`profile.rs`](../../crates/damageprofiler-core/src/profile.rs) and in the command, [`profile.rs`](../../crates/damageprofiler-rs/src/profile.rs); [`schema/damageprofiler-rs-1.1.schema.json`](../../schema/damageprofiler-rs-1.1.schema.json) |
| Evidence | [`tests/filters.rs`](../../crates/damageprofiler-rs/tests/filters.rs), the filtered cases of [`tests/report_command.rs`](../../crates/damageprofiler-rs/tests/report_command.rs) and [`tests/summary_file.rs`](../../crates/damageprofiler-rs/tests/summary_file.rs); the runs below |

## What the other tools do

- **samtools 1.25**, run from the pinned container: `view -F` and `-f` take a number or names (`UNMAP`, `DUP`, …); a number is read by C's rules, so `010` is octal 8. `view -q 30` keeps MAPQ 30 and above, 255 among them, and `-q 255` keeps only 255.
- **mapDamage 2.2**: `--min-basequal` turns a read base below it into `N`, and the reference base under it too, so the pair is not counted. A read without qualities is counted whole, with a warning. It always leaves out the five flags that `profile` leaves out unless told otherwise, and has no filter on mapping quality or length; its `--length` is the number of positions counted, as `--window` is.
- **PMDtools 0.60**: `--requiremapq` keeps MAPQ at or above the value; `--minlength` and `--maxlength` compare the length of the stored sequence; `--requirebaseq` is checked by each of its tables, some with `>` and some with `>=`. Flags are not looked at.
- **DamageProfiler 1.1**: `-only_merged` keeps reads whose names begin with `M_`. AdapterRemoval 2.3.4 also names merged reads that were trimmed afterwards `MT_` (`main_adapter_rm.cpp`), and those it leaves out.

## Decision

- **Seven options of `profile`**, described in [docs/profile-output.md](../profile-output.md#filters). `legacy` keeps the options of DamageProfiler 1.1, `-only_merged` with its behaviour among them.
- **Flags as samtools takes them**: a decimal or hexadecimal number, or names, ours or samtools', in any case. `--exclude-flags` replaces the five of the default, as `-F` does. A decimal number with a leading zero is refused, since samtools reads it as octal and the same text should not mean two things.
- **Unmapped reads are always left out.** They have no alignment to count, so `unmapped` is added to any set of `--exclude-flags`, and `--require-flags unmapped` is a usage error. So is any filter that no read could pass: a flag both required and left out, and a shortest length above the longest. The message names the default of `--exclude-flags` when that is where the flag comes from.
- **Mapping quality 255**, which SAM uses for a mapping quality that is not available, passes `--min-mapq`, as with samtools.
- **`--only-merged` keeps `M_` and `MT_`**, both of AdapterRemoval's prefixes for merged reads.
- **Lengths are those of the molecule**, clipped bases included: the lengths of `lengths.tsv`, so that a filter on lengths and the table of lengths agree.
- **Base quality takes out a column, not the read.** A read base below `--min-baseq` is not counted, and neither is the reference base under it, as in mapDamage. The positions of the other bases, the read's length and its edit distance stay as they were. A deletion has no quality and is counted.
- **A read without qualities is left out under `--min-baseq`**, as `no_base_qualities`, where mapDamage counts it whole. With a lowest quality asked for, a base that cannot be checked is not counted, and leaving out the read says so in a number rather than in a warning.
- **One reason per read**: the first that applies, flags in a fixed order first, then required flags, mapping quality, name, length and qualities. All seventeen are always in `reads.filtered`. The number of bases taken out by `--min-baseq` is not counted: it would depend on the window, and the counts of the tables show it.
- **Filters come after places and the share**: a read outside `--references`, `--regions` or `--subsample` is not looked at. `--max-reads N` stops at `N` reads that passed.
- **Format 1.1 of the summary file.** The settings of the filters are new keys, and `excluded_flags` can name seven more flags. The rule for versions now says that a name added to those a list can hold raises the second number, like a key added: a program that knows the old names can pass over a new one. The schema of 1.0 stays, and `report` reads both formats; a file of 1.0 is drawn as the run with the default filters that it was.
- **Nothing changes for a run without filters** but the summary file: the tables, the plots, the report, the messages and the exit code are the bytes they were. The report shows a row for a reason only if the run's filters check it, and the settings of a filter only where they differ from the default.

## Evidence

- The test of each filter writes 3,000 generated reads with flags of pairs, unmapped and supplementary reads, mapping qualities from 0 to 255, merged names and names that only look like them, and qualities from 2 to 41 or none. It decides by its own code which reads a filter keeps and why, writes those reads into a copy and runs `profile` on the copy without filters. The six tables must be the same bytes, and `reads.filtered` must hold the test's counts.
- For `--min-baseq` no copy can take out single bases, so with a window of 500, longer than every read, the test counts the read and inserted bases below the quality from the CIGAR strings and qualities. That many counts are missing from the 5' end of `counts.tsv` and of `composition.tsv`; no count is larger and no row new, as a read base `N` would make one; deletions, lengths and edit distances are unchanged; and `--min-baseq 0` writes the bytes of a run without it.
- Twenty-two planted mistakes, from the order of the flags to the reading of the summary file: 21 were caught. The one not caught, a deletion taken out by the quality check, changed nothing, because a deletion has no quality, and the check that excluded it was removed.
- `cargo xtask determinism`: of 6,815 files of 914 runs, only the 176 `damageprofiler-rs.json` differ from those before this change, on arm64 and x86_64 alike.
- On `HG00096.chrom20.bam`, 2.9 million records, one thread: 1.84 s before and 1.85 s after, five runs each; 1.89 s with `--min-mapq 25 --min-length 30 --min-baseq 20`, which left out 50,235 reads for their mapping quality.
