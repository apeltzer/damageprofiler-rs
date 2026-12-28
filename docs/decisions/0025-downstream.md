# 0025: The programs that read the tables of mapDamage

| | |
| --- | --- |
| Status | Accepted on 2026-12-21 for gargammel and MultiQC, and on 2026-12-28 for pmd-mask, which was run with M6-06 ([decision 0038](0038-differential-reads.md)) |
| Issue | M4-10 |
| Question | [PLAN.md](../../PLAN.md), section 6, downstream: "pmd-mask and gargammel's `mapDamage2prof` read the mapDamage-format output"; milestone M4: "Downstream consumers: pmd-mask, gargammel `mapDamage2prof`, MultiQC mapdamage module" |
| Code | The gargammel step of [`xtask/src/differential.rs`](../../xtask/src/differential.rs); no change to the tables |
| Evidence | [`tests/downstream.rs`](../../crates/damageprofiler-rs/tests/downstream.rs) against the golden cases `mapdamage2prof/*` and `deamsim/*`; [`tests/differential/record.md`](../../tests/differential/record.md) |

## What there was

`profile --emit mapdamage-2.2.3` writes mapDamage's tables (decision [0017](0017-mapdamage-tables.md)). They are mapDamage's but for their first line, which names this tool, and the order of the rows of `lgdistribution.txt`. The second line names the input and reference as they were given. MultiQC's mapDamage module, which reads the frequency files and `lgdistribution.txt`, was already compared on real data by `cargo xtask differential` since M4-02.

Three programs read `misincorporation.txt`:

- gargammel's `mapDamage2prof` turns it into the profiles of its simulator.
- gargammel's `deamSim -mapdamage` reads it itself, to put damage at its rates on fragments.
- pmd-mask masks the bases of reads up to the position where its frequency falls below a threshold.

## Decision

- **No change to the tables.** gargammel makes the same of them as of mapDamage's. *Alternative:* a first line like mapDamage's, which would hide which program wrote the table.
- **gargammel 1.3.1 is pinned** in `reference-tools/manifest.toml`, from its Bioconda container, as two tools: `mapdamage2prof` and `deamsim`.
- **Golden cases on both tables.** Each runs one program of gargammel on mapDamage's recorded `misincorporation.txt` (`*-mapdamage`) or on that of `profile` for the same inputs (`*-ours`):
  - `mapDamage2prof` with `-single`, `-double` and `-both` on the tables of `mapdamage/library` and `mapdamage/two-refs`;
  - `-double` on the table of `mapdamage/qualities-q20`;
  - `deamSim -mapdamage` with the protocols `single` and `double`, seed 1, on 500 fragments, on the table of `mapdamage/library`.

  `mapdamage/library` is a new case: mapDamage on the 1,000 synthetic reads of `library.sam`, whose damage gives `deamSim` rates that change bases.
- **Our tables are committed** in `tests/fixtures/downstream/`, written by `make_downstream.sh`. `tests/downstream.rs` checks three things:
  - `profile` still writes them, apart from the version in the first line;
  - the cases were recorded on them, by the SHA-256 in `provenance.json`;
  - each pair of cases has the same exit code and the same files.

  *Alternative:* golden cases on mapDamage's tables alone. Then the claim would rest on gargammel skipping comment lines, which the cases would not show.
- **The same on real data.** `cargo xtask differential` runs the five programs of gargammel on the two tables of every run against mapDamage, after MultiQC. Each has to end the same way on both, with the same messages and the same files. The record says so, and names the runs where gargammel stopped on both.
- **The fourth line of `--min-baseq`.** gargammel takes the fourth line of a table for its column names. With `-Q`, mapDamage writes a comment there about the bases of low quality left out, and gargammel stops with `wrong header field`. `profile --min-baseq` writes the same line, and gargammel stops alike. It reads the table once that line is gone. *Alternative:* leave the line out of the tables of this tool. That would differ from mapDamage's layout, which other readers may rely on, so it is documented in `docs/profile-output.md` instead.
- **pmd-mask was not run here**, but later, with M6-06: [decision 0038](0038-differential-reads.md). It has no container on Bioconda or quay.io and is not on crates.io. Its release v0.3.2 has a Linux binary, and its source builds with Cargo. Running either is outside the pinned containers of the harness. Its parser, read in the source of v0.3.2, takes the table as tab-separated with a line of column names, skips lines that begin with `#`, and uses the columns `Chr`, `End`, `Std`, `Pos`, `C`, `G`, `C>T` and `G>A`. Those columns of the tables of `profile` are mapDamage's (decision 0017). That is a reading, not a run.

## Evidence

- **Recorded runs.** 9 pairs of golden cases (18 cases), and the test that checks them:
  - Of `mapDamage2prof`: the same `5p.prof`, `3p.prof`, standard output and standard error from both tables of `library` and `two-refs` in all three modes.
  - Of `deamSim`: the same 500 damaged fragments from both tables of `library` with both protocols.
  - On the tables of `qualities-q20`, exit code 1 and the same message for both.
- **Real data.** `cargo xtask differential`, 7 runs against mapDamage of 197 to 5,640 reads: two mammoth mitochondrial captures, one also without `MD` tags and once with `-Q 20`; bwa mem on a modern human region, with pairs and with duplicates; minimap2 on SARS-CoV-2.
  - gargammel wrote the same 8 files from both tables of 6 runs: three pairs of profiles and two sets of damaged fragments.
  - In the run with `-Q 20` it stopped on both tables with the same message.
  - MultiQC parsed the same data from both, as before.
- **Planted mistakes.** Each fails a test or the step:
  - an extra comment line in the tables of `profile`, which fails `tests/downstream.rs` and the gargammel step of `cargo xtask differential` (MultiQC still parses the same data from such a table);
  - a count changed in a committed table;
  - a profile changed in the recording from our table;
  - the exit code of a recording changed;
  - a case without its pair.
