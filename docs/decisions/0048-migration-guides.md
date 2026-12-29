# 0048: The migration guides name every option of the original tools

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-04 |
| Question | What the guides for users of DamageProfiler, mapDamage2 and PMDtools contain, and how they stay right |
| Code | [`docs/migration`](../migration/damageprofiler.md), [`crates/damageprofiler-rs/tests/migration.rs`](../../crates/damageprofiler-rs/tests/migration.rs) |

## Decided

- **A page for each tool, with every option of its help.** An option without a counterpart is listed with "none". The alternative, a list of the common options, leaves readers to find out by trying whether the rest exists.
- **Tests hold the pages to both sides.** One compares the options on each page with those of the original's help, which are written down in the test. One looks up every option of this tool in its own help. One runs the commands of the pages on a small file. Whether two options mean the same is for people to judge.
- **DamageProfiler 0.4.9 has a table of its own**, since nf-core/eager 2 runs it.
- **bamUtil, pmd-mask and PyDamage have no page.** The issue names three tools, and [`trim`](../trim-output.md#compared-with-bamutil) already has a table for bamUtil.

## Found

- `legacy` refuses `-Xmx`, which nf-core/eager passes to DamageProfiler. The guide says to leave it out. Whether `legacy` should ignore it is a question for the nf-core module (M8-09).
- In PMDtools 0.60, `--maskterminalbases` changes no read: on the 1,000 reads of `library.sam` the output is the input. `--maskterminaldeaminations 3` masks at most one base of a read, within the first or last four.
