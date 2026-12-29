# 0047: The output reference is held to what the program writes

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-03 |
| Question | How the documentation of files, columns and keys stays complete |
| Code | [`crates/damageprofiler-rs/tests/documented.rs`](../../crates/damageprofiler-rs/tests/documented.rs), [`xtask/src/docs.rs`](../../xtask/src/docs.rs), [`schema`](../../schema) |

## Decided

- **[One page lists every file](../files.md).** A test runs `profile`, `fit`, `report` and `legacy` and compares the files they write with the page, in both directions.
- **Every column is described in the section of its table.** A test reads the headers of all twelve tables and looks for each name there. It cannot judge whether the description is right.
- **The pages of the JSON files are made from their schemas**, by `cargo xtask docs`. A key without a description is an error. The schema of format 1.8 got descriptions for the keys that had none; what it accepts is the same.
- **`fit.json` gets a schema and format version 1.0.** It had 0.1 because it could still change; its content stays as it was. Like that of the summary file, the schema refuses every key that it does not describe. The alternative was to wait for the release, but a layout without a schema is not a reference.

## Found

With `--jukes-cantor`, `settings.composition.from` in `fit.json` is `equal`, which was not documented.
