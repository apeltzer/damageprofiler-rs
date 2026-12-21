# 0024: The kind of library that the damage shows

| | |
| --- | --- |
| Status | Accepted on 2026-12-21 |
| Issue | M4-09 |
| Question | [PLAN.md](../../PLAN.md), section 4, tier 2: a check of the observed pattern against the declared library type, as pmdshodh has it |
| Code | The sites, the rules and the notes in [`pattern.rs`](../../crates/damageprofiler-core/src/pattern.rs); `strata[].pattern` and the groups that disagree in [`profile.rs`](../../crates/damageprofiler-core/src/profile.rs); the report in [`profile/report.rs`](../../crates/damageprofiler-core/src/profile/report.rs); the notes on standard error in [`damageprofiler-rs/src/profile.rs`](../../crates/damageprofiler-rs/src/profile.rs); [`schema/damageprofiler-rs-1.8.schema.json`](../../schema/damageprofiler-rs-1.8.schema.json) |
| Evidence | [`tests/pattern.rs`](../../crates/damageprofiler-rs/tests/pattern.rs) against the golden cases `pmdshodh/*`, on the fixtures that [`make_kinds.sh`](../../tests/fixtures/make_kinds.sh) writes and on eight others; [`tests/summary_file.rs`](../../crates/damageprofiler-rs/tests/summary_file.rs); [`tests/report_command.rs`](../../crates/damageprofiler-rs/tests/report_command.rs); the measurements below |

## What there was

`--library` and `--treatment` say which of the counts are the damage of the library (decision [0019](0019-library-and-treatment.md)). They are the user's word: a single-stranded library counted as double-stranded shows the background `G>A` at its 3' end as its damage, and a library treated with UDG-half counted as untreated shows a curve that drops after the first base. Nothing said so. pmdshodh 0.4.2 compares the damage of the reads with its own `--library` and `--treatment` and writes a note where they disagree; it never changes the mode. Its rules and cutoffs were set on real libraries of every kind: untreated, UDG-half and full-UDG libraries, double- and single-stranded, and modern DNA, which must give no call.

## Decision

- **pmdshodh's sites, rules and cutoffs, unchanged.** Eight rates: at the 3' end, `C>T` and `G>A` at the last base in any context, and `C>T` and `G>A` at a CpG that ends the molecule; at the 5' end, `C>T` outside CpG context at the first base, at the second, and at bases 21 to 25 together as the background, and in CpG context at the first base. The strandedness, the treatment, the cutoffs (500 sites, z of 5, 0.005 and twice for the strandedness; 0.04, 0.15 and 0.35 for untreated and UDG-half; 0.02, 0.02 and three times for full UDG) and the order of the tests are those of pmdshodh 0.4.2, so that a user of both sees one call. pmdshodh is MIT-licensed; [CREDITS.md](../../CREDITS.md) names it. *Alternative:* cutoffs of this project's own, set on its datasets. It has no single-stranded or UDG-half library yet (OP-13), and two tools that call the same library differently would help no one.
- **The sites are sums of the counts of the tables.** No second pass over the reads: the eight numbers are cells of `counts.tsv`, both strands together, under an `A`, `C`, `G` or `T` of the read. They are counted after the filters, with `--min-baseq` and `--mask-bed`, and with the reads of pairs as the ends of their fragments, so the check sees the reads that the tables show. The calls change nothing that is counted. *Alternative:* count them in a pass of their own, read by read, as pmdshodh does. It would match pmdshodh in the two cases below, and cost a second walk over every read.
- **Two differences are kept.** pmdshodh counts a base at the 5' end only where more than 10 bases follow it; the counts of the tables have no lengths, so the background takes in bases near the 3' end of reads shorter than 35 bases (D-36). pmdshodh takes the CpG context of a `C` from the reference base of the next read base, across a deletion; the tables take it from the reference (D-37), as everywhere in `profile` (D-30). *Alternative for D-36:* a table of the 5' bases by length, to leave out the short reads, which would be counted for every read to serve one rate.
- **The background needs the whole of bases 21 to 25.** With a `--window` of fewer than 25 positions the treatment is not called. *Alternative:* the background of the positions there are. The cutoffs were set on five positions, and a background closer to the end holds more damage.
- **All reads and each group of the tables.** The groups of `--by` are checked too, those with at least `--min-reads-per-stratum` reads: libraries of different kinds in one file are told apart by `--by library` or `--by read-group`, and their mixture can show no clear pattern. *Alternative:* all reads only, which would miss one wrong library among many.
- **A note, never a warning or an error.** A disagreement gives a line on standard error that says what the reads show, in rates, and which option they were counted with; one more line names the groups that disagree, the first ten. The exit code stays 0. No call gives no line. *Alternatives:* a warning or an exit code, which a pipeline would stop on for contaminated or mixed libraries that the check cannot judge; or counting with the kind the reads show, which would make the tables depend on the data.
- **Format 1.8 of the summary file**: `strata[].pattern` for all reads and every group, with the calls (`seen`), whether they are those of the settings (`agrees`), whether the CpG at the 3' end made the call (`by_cpg`), and the eight sites with `sites`, `changed` and `rate`. A program can judge the call by the numbers behind it. `report` finds the pattern in the counts and does not read the key, so files before 1.8 get the same line. *Alternative:* the calls without the sites, which pmdshodh's `mode_check` gives partly.
- **A line in the report** under the numbers of all reads and of each group: the kind that the damage shows, `not clear` where there is no call, and where it disagrees the sentences of the note. *Alternative:* a column in the table of groups, which would say less.
- **Not here:** `legacy`, which has the options of DamageProfiler 1.1, and a library-type call for the fit of M5, which takes `--library` as it is.

## Evidence

- **Seven kinds of library.** `make_kinds.py` writes 8,000 reads of 35 to 70 bases on `library.fa` for each of: double-stranded untreated, UDG-half and full UDG, single-stranded untreated and UDG-half, modern; and single-stranded untreated with reads of 26 to 34 bases. pmdshodh 0.4.2 `damage` recorded each with its kind, and `ss_none` as `--library ds` and `ds_full` as `--treatment none` (cases `pmdshodh/kind-*`). In all nine, `strata[0].pattern` has pmdshodh's calls and agreements, and its rates and numbers of sites bit for bit, apart from the background of the short reads: 0.0059 in pmdshodh, 0.0315 here, with the same call, untreated (D-36).
- **Clips, indels, flags and pairs.** On `library.sam`, `indels.sam`, `softclip.sam`, `pmdtools_edges_deletion_and_clip.sam` and `pmdtools_edges_plain.sam` the rates and sites are pmdshodh's bit for bit; on `library_pairs.sam` with `--pairs reads` and `flags.sam` with `--exclude-flags unmapped` too, since pmdshodh scores each read of a pair as a molecule and every read whatever its flags. With the default flags, one read with a CpG at its 5' end is left out. On `pmdtools_edges_indel_context.sam` the `C>T` at the second base differs: one `C` there is before a deleted `G` (D-37).
- **Real data**, pmdshodh 0.4.2 from the pinned container, this tool with `--exclude-flags unmapped --pairs reads`. The calls are the same on all five: JK2067 (125,285 reads) double-stranded without a treatment call, JK2134 double-stranded and untreated, in its 201,983 reads of more than 30 bases with matches only that `cargo xtask differential` derives for PMDtools (pmdshodh refuses the file as it is, in which some `MD` tags are longer than the alignment), the mammoth mitochondria JK2782 and JK2802 (1,197 and 1,544 reads) and the modern HG00096 chromosome 20 (2.9 million reads) no call. Every rate and number of sites is pmdshodh's but the background, most of all on JK2067, 0.00084 in pmdshodh and 0.00099 here (D-36); on HG00096 also the `C>T` at the second 5' base and the CpG at the 3' end, with 21,457 sites against 21,465. Without the reads with insertions or deletions, HG00096 differs in the background only (D-37).
- **The rules.** Unit tests in `pattern.rs` give the rules the rates that pmdshodh's tests list for real libraries, BER11, UKY001, a wolf, I19359, Motala3, JK2067 and NA12878, with its calls; the cutoffs on both sides of each boundary; too few sites on either side; opposite calls of the two strandedness tests; and the sites taken from each cell of a tensor and from no other, also with a window of 24.
- **The sums.** `tests/summary_file.rs` adds up the entries of `strata[].counts` for every one of 255 strata in the runs it checks against schema 1.8 and finds the eight numbers of `strata[].pattern`, and their rates.
- **The notes and the report.** A single-stranded UDG-half library counted with the defaults gives both notes, and the report both sentences, escaped; counted as what it is, neither. Two read groups, one double- and one single-stranded, show no strandedness together, and grouped by read group the note names the single-stranded one, or the double-stranded one when they are counted as single-stranded; a group too small for the tables is not named. Reads that show `G>A` only at a CpG that ends the molecule are called double-stranded by the CpG, which the summary file and the note say. The note names ten groups and counts the rest. `report` draws the page of a grouped run with a group that disagrees as `profile` drew it, and a file of format 1.7 without `pattern` as one of 1.8.
- **The same output.** `cargo xtask determinism --real`, with 8 more runs on the kinds of library, 3,631 runs, 70 of them on real data, against the parent of this change: `legacy` writes the same in all 751 of its runs, and so do the 2,077 runs of `profile` that end with an error. The 803 runs of `profile` that write files, 758 on fixtures and 45 on real data, write another summary file, of format 1.8, and another report, with the new line, and every other file, the exit code and standard output the same. Standard error is the same but in six runs, which get a note: four on the kinds of library, and the two on JK2134 counted as UDG-half and full UDG, an untreated library (`C>T` at 8.6 % of the first and 5.1 % of the second 5' bases). The list of an `x86_64` build under Rosetta 2 is the same as that of the `arm64` build in all 3,631 runs.
- **Planted mistakes.** 47, one at a time. In the rules:
  - the 500 sites taken as more than 500;
  - the difference, the ratio or z of the strandedness left out, or the sign of z for double-stranded reversed;
  - opposite calls of the two tests kept, the CpG tried first, or never said to have made the call;
  - the background not needed for the treatment, or the excess taken without it;
  - the cutoff of UDG-half set to that of untreated, or the ratio taken of the rates and not of the excesses;
  - each of the five conditions of full UDG left out;
  - z over the other side's number of sites.

  In the sites:
  - the background one position off, or taken from a window that ends inside it;
  - the first base in any context, or the second base taken at the first;
  - the CpG of the first base with the bases of unknown context;
  - `C` and `G` swapped at the 3' end, or the last `C` outside CpG only;
  - the `C` of the CpG at the 3' end taken at the last base, or its `G` in any context;
  - one strand only, or other read symbols than `A`, `C`, `G` and `T` taken as sites.

  In the output:
  - the agreements of strandedness or treatment reversed, or a disagreement needing both;
  - the CpG left out of a sentence, or its rates swapped;
  - eleven groups named, or "and N more" lost;
  - each of the two notes left out;
  - the summary file written for the default library, with a rate of `null`, without `by_cpg`, or with the second base as the background;
  - the groups checked against the default library;
  - the line of the report or its verdict left out, or not escaped.

  44 failed a test at once. Three got through and fail the tests added for them:
  - z over the other side's number of sites, which a unit test with unequal numbers shows;
  - `by_cpg` written as `false`, which reads that show `G>A` only at a CpG that ends the molecule show;
  - the groups checked against the default library, which the two read groups counted as single-stranded show.
- **Time and memory.** On chromosome 20 of HG00096, 2.9 million reads, one thread, on an Apple M3 Max, with hyperfine 2.0.0 (median of 11), there is no change:

  | Run | Before | After |
  | --- | --- | --- |
  | `profile` without `-r` | 1.867 s, 6.4 MiB | 1.863 s, 6.5 MiB |
  | `profile -r` | 2.023 s, 67.6 MiB | 2.031 s, 67.7 MiB |
  | `legacy` | 1.938 s | 1.937 s |

  The number of instructions differs by less than 0.06 % in each. The cost is in the groups:
  - With 400,000 random reads on 100,000 contigs (`spikes/strata/make_contigs.py 100000 400000`), `profile --by reference` gives 95,999 groups. It took 16.15 s against 15.24 s (median of 5, 6 % longer), with 282 MiB against 280 MiB.
  - A profile of the run puts 0.1 s of that in the check, which copies each group into a full tensor once more. The rest is in writing the summary file, 14 % larger (939 MB against 824 MB) with the eight sites of every group.
