# 0013: `report` draws the plots and the report again from the summary file

| | |
| --- | --- |
| Status | Accepted on 2026-12-20 |
| Issue | M3-05 |
| Question | [PLAN.md](../../PLAN.md), section 7: "`damageprofiler-rs report`: Re-render plots and HTML from a results JSON". [0009](0009-summary-file.md): the summary file holds the numbers of the tables "so that `report` and `fit` can read it alone" |
| Code | `SummaryFile` in [`profile/summary.rs`](../../crates/damageprofiler-core/src/profile/summary.rs); `Page` in [`profile/report.rs`](../../crates/damageprofiler-core/src/profile/report.rs); `Counts::add_n` in [`counts.rs`](../../crates/damageprofiler-core/src/counts.rs); the command in [`report.rs` of the binary](../../crates/damageprofiler-rs/src/report.rs) |
| Evidence | [`tests/report_command.rs`](../../crates/damageprofiler-rs/tests/report_command.rs), `the_summary_file_gives_back_what_the_report_is_drawn_from` in [`tests/groups_of_reads.rs`](../../crates/damageprofiler-core/tests/groups_of_reads.rs), the unit test of `Counts::add_n` |

## Decision

- **The same files as `profile`, byte for byte.** `report -i results/damageprofiler-rs.json -o DIR` writes `plots/` and `report.html`. With the options of the run they are the files that `profile` wrote; with other options, the files that `profile` would have written with them. Uses: the same `--ymax` for several samples after the fact, another title, more or fewer positions, or the report of a run made with `--no-report`.
- **One page, two sources.** The report is drawn from a `Page`: the facts of the run, the counters of all reads, and the groups with their reads. `profile` fills it from the run in memory and `report` from the file, and the same code draws both. The plots of all reads come from one function for both commands too.
- **The counters are rebuilt from whole numbers.** `counts`, `lengths` and `edit_distance` of an entry give back its counters exactly; the core test compares them with those of the run. The curves `C>T` and `G>A` and the summary of the lengths follow from these and are not read, so a frequency is never read back from its decimal form.
- **Options**: `-i FILE` (`-` for standard input), `-o DIR`, and the plot options of `profile`: `--no-plots`, `--no-report`, `--plot-positions`, `--ymax`, `--title`. The title is the file name of the run's input, as `profile` chose it, unless given. `--plot-positions` above the window of the run is exit code 1, as in `profile`; it can only be checked once the file is read. `--no-plots` with `--no-report` is exit code 1, since there is nothing to write. `-o` is required, as for `profile`; the folder of the run is a valid choice *(yours)*.
- **Which files are read.** Format 1.0 and any later 1.x, whose keys that 1.0 does not have are passed over, as [0009](0009-summary-file.md) promises a reader written for 1.0. Another format is exit code 3, "not supported", like a CRAM version that cannot be read *(yours)*. Exit code 2 for a file that is not JSON, that has no `tool_name` of this program (such as `dmgprof.json` of `legacy`), that was written by another command, or that has a value that does not fit.
- **Everything is checked before anything is written.** Every entry of `strata` is read once when the file is read: its keys, its counts, a window as long as the run's, no entry twice, a context that goes with its reference base, and lengths and edit distances that add up to its reads; all reads must have the number of reads used. A message names the place of the value, such as `strata[0].counts[3].counts: 24 counts, for a window of 25`. Drawing cannot fail afterwards.
- **The groups stay text.** The file is read as text, the groups as slices of it (`serde_json`'s `raw_value`, a feature, no new crate), and an entry is parsed when it is checked and again when it is drawn, one at a time. Parsing the whole file into JSON values first took 1.27 GB for a file of 30 MB with 5,000 groups; as text, it takes 43 MB. `float_roundtrip` is on as well, so that the fraction of `--subsample` comes back as the same number and the page shows the same digits.
- **Another version** *(yours)*. A file written by another version of the program is drawn. The header of the page keeps the version that counted, the `generator` names the one that drew, and the footer says "Counted by damageprofiler-rs X with `profile`, drawn by damageprofiler-rs Y with `report`"; `report` says so on standard error. With the same version, the page does not say that it was drawn again, so that it stays the file of the run.
- **The footer of every report changed** from "in the tables of this folder" to "in `damageprofiler-rs.json` and the tables written with it", which is true wherever the page is written.

## What the tests check

[`tests/report_command.rs`](../../crates/damageprofiler-rs/tests/report_command.rs):

- **The files of `profile`, drawn again**, byte for byte, in 15 runs: `basic.sam`, `flags.sam`, reference bases from a FASTA file, `--by reference` with a title that needs escaping, a window of 10 with `--plot-positions` and `--ymax`, `--subsample` with `--max-reads` by read group and sample, `--min-reads-per-stratum` that leaves groups out, `--regions`, `--references` with `--by reference`, a file with only a header, 105 read groups (with the limits of the report), a read group named `a<b>&"c'd`, a window of 300, a window of 1, and standard input. No other file is written.
- **Other options**: a run without options, drawn again with `--ymax`, with `--plot-positions` and `--title`, with `--no-plots` and with `--no-report`, gives the files of a run with those options, and the summary file on standard input gives those of the file.
- **Files that do not fit**, each with its exit code and message, and nothing written: a missing file, text, a JSON list, `dmgprof.json` of `legacy`, another `tool_name`, format 2.0, another command, a list of counts one short, one read too many, an entry twice, a context that does not go with `A`, a number of used reads that is not that of all reads, a symbol that is none, an unknown key of `--by`; and three wrong uses of the options.
- **Format 1.7** with new keys at the top, in the settings and in an entry gives the files of 1.0.
- **Another version**: the plots are the same, the page names both versions, and apart from those lines it is the page of the run.

The core test reads the summary files of a run with groups, on one thread and on three, with and without groups left out of the tables, and compares the rebuilt counters of all reads with those of the run, the plots and the page with those of `ProfileReport`, and the page drawn by another version.

Fourteen mistakes were planted in the reader and in the command. Thirteen each fail a test: the context of counts ignored, the strands of the lengths swapped, the edit distances not read, a group drawn from all reads, the stop at `--max-reads` lost, the number of groups counted taken from the file's groups, the file of the regions lost, the reference sequences lost, the other version always named, a list of counts too short accepted, the title taken from the name of the summary file, format 2 read, reads that the lengths do not add up to accepted. The fourteenth, `--plot-positions` not limited to the window by default, changes no file: the drawing code limits the positions to the window as well.

`cargo xtask determinism` gives the same list as before apart from the 176 `report.html` files, whose footer changed; an x86_64 build under Rosetta 2 gives the same list as arm64. `report` itself is not among those runs; the test above runs on all three platforms of CI and compares its output with that of `profile` on the same machine.

## Not done

- **`legacy` output.** `report` reads the summary file of `profile` only; `dmgprof.json` of `legacy` does not hold the counts.
- **Several summary files on one page**: MultiQC (M3-07).
