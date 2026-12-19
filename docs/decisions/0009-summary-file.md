# 0009: The summary file holds the tables, in format 1.0 with a schema

| | |
| --- | --- |
| Status | Accepted on 2026-12-19 |
| Issue | M3-01 |
| Question | [PLAN.md](../../PLAN.md), milestone M3: "Versioned native JSON with a published JSON Schema". Section 7 says that `report` re-renders plots and HTML "from a results JSON" and that `fit` estimates damage parameters "from a results JSON, mapDamage tables, or an alignment file" |
| Code | `stratum_json` and `write_json` in [`profile.rs`](../../crates/damageprofiler-core/src/profile.rs), [`json_layout.rs`](../../crates/damageprofiler-core/src/json_layout.rs), [`schema/damageprofiler-rs-1.0.schema.json`](../../schema/damageprofiler-rs-1.0.schema.json) |
| Evidence | [`tests/summary_file.rs`](../../crates/damageprofiler-rs/tests/summary_file.rs) |

## Decision

- **`damageprofiler-rs.json` holds the numbers of the tables.** For all reads and each group it has what it had (reads, the summary of the lengths, the curves `C>T` and `G>A`) and now also `counts`, `lengths`, `edit_distance` and `composition`: the numbers of `counts.tsv`, `lengths.tsv`, `edit_distance.tsv` and `composition.tsv`. `report` and `fit` will need the file alone, as section 7 of the plan has it *(yours)*.
- **Counts as one entry per kind, with an array over the positions.** An entry names `end`, `strand`, `reference`, `read` and `context` and has `counts`, one number for each position of the window. There is an entry for every combination that was seen at a position, as `counts.tsv` has a row for every combination seen. The alternative, nested objects (`counts["5p"]["+"]["C"]["CpG"]["T"]`), gives keys that only exist for some symbols; a flat list of entries is read into a data frame in one step.
- **Format 1.0.** A key added raises the second number, and a reader written for 1.0 can pass over keys it does not know. A key removed or renamed, or a value that means something else, raises the first *(yours)*. The tool's own version is a different number: the plan has 0.2 after M3.
- **The schema**, JSON Schema draft 2020-12, is `schema/damageprofiler-rs-1.0.schema.json` in the repository. Its identifier is its address on the main branch, `https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/schema/damageprofiler-rs-1.0.schema.json`, which serves it once this change is merged *(yours: the documentation site of M8 could serve it instead)*. It refuses every key it does not describe. The schema of each version stays.
- **Layout.** Arrays of numbers on one line, and an entry of `counts` on one line; otherwise one key on a line. With `serde_json`'s own layout, one number on a line, the file of one stratum at a window of 25 would be several thousand lines long.

## What the tests check

[`tests/summary_file.rs`](../../crates/damageprofiler-rs/tests/summary_file.rs):

- **The schema is a schema** of draft 2020-12, checked against the draft's meta-schema, and its name, identifier and `format_version` are those of the version that the program writes.
- **Every summary file fits it**: 174 runs that finish, out of every alignment file of the fixtures without a reference and with each FASTA file there, generated reads with read groups by every key of `--by` (names with escapes among them), windows of 1 and 300, `--subsample`, `--max-reads`, `--references`, `--regions`, `--min-reads-per-stratum` from 0 to a million, and three threads.
- **The tables follow from the file**: for the same runs, `counts.tsv`, `lengths.tsv`, `edit_distance.tsv` and `composition.tsv` written again from the summary file are the files, byte for byte, and its curves are the columns of `frequencies.tsv`.
- **The schema refuses** fourteen changes to a valid file: a key at the top, in the settings, among the reasons to skip, in a stratum or in the composition; another format version; keys for all reads; a group without keys or with a key that `--by` does not have; all reads not first; a context for a reference `A` and none for a `C`; a length that no read has; a frequency above 1.

Three mistakes planted in the writer (the strands of the composition swapped, entries without a count kept, read and context in the other order) each fail a test.

The validator in the tests is the crate `jsonschema` 0.66.1 (MIT), without its default features, so that it fetches nothing over the network. It is a dependency of the tests only and adds 42 crates to the lock file.

## What it costs

The tables are the same as before, byte for byte. The summary file grows: on `HG00096.chrom20` with `--by read-group` (four strata) from 17 kB to 172 kB, and on `jk2067` with a window of 300 from 28 kB to 239 kB. A group takes about as much room in the summary file as in the tables, so a run with many groups writes about twice as much as before.

## Not done

- **MultiQC.** The module for DamageProfiler reads `dmgprof.json` of `legacy`. Reading this file is M3-07.
- **Frequencies.** The file has the curves `C>T` and `G>A`, not the other ten of `frequencies.tsv`; they follow from `counts`.
- **Groups below `--min-reads-per-stratum`** are listed in `strata.tsv` only, as before.
