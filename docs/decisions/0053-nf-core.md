# 0053: Modules for nf-core, and a patch for nf-core/eager

| | |
| --- | --- |
| Status | Accepted on 2026-12-29. The modules were proposed on 2026-12-30: [nf-core/modules #14651](https://github.com/nf-core/modules/pull/14651) and [#14653](https://github.com/nf-core/modules/pull/14653). The patch for eager was not. Changed on 2026-12-31: the files are no longer kept here ([0054](0054-packaging-elsewhere.md)) |
| Issue | M8-09 |
| Question | How the program gets into nf-core's pipelines, and what `legacy` does with `-Xmx` |
| Code | [nf-core's modules](https://github.com/nf-core/modules/tree/master/modules/nf-core/damageprofilerrs); until 0054, [`contrib/nf-core`](https://github.com/apeltzer/damageprofiler-rs/tree/ebbde5e2d715d538a48a9258d45678c51c95bc06/contrib/nf-core); `is_for_java` in [`legacy.rs`](../../crates/damageprofiler-rs/src/legacy.rs) |

## Decided

- **Options for Java are ignored by `legacy`**: every argument that begins with `-Xm`, `-XX` or `-D`, wherever it stands. That is the rule of the start script in the Java tool's Bioconda package, which takes them out before DamageProfiler sees the rest. nf-core/eager passes `-Xmx`. The alternative was to go on refusing them, so that every pipeline has to be changed.
- **Two modules, `damageprofilerrs/legacy` and `damageprofilerrs/profile`.** nf-core's names have no hyphen; its module for dedup-rs is `deduprs`. The other commands can follow when a pipeline needs them.
- **`legacy` keeps the interface of the module `damageprofiler`**, so that a pipeline changes two names. `profile` has one output for each kind of file.
- **In nf-core/eager, the program takes the place of the Java tool** under the same value, `--damagecalculation_tool damageprofiler`, as dedup-rs took that of DeDup. The alternative was a third value beside `mapdamage`. eager's maintainers decide.
- **The modules were submitted after the release**, because nf-core takes tools from Bioconda. Their copies here are those of the pull requests, with the version and the containers of 1.0.0. The patch for eager waits until nf-core has `damageprofilerrs/legacy`.
- **The patch has only what is written by hand.** What nf-core's tools generate would be out of date by then.

## Checked

`test.sh` and `test-eager.sh` run in CI on pull requests that touch the modules or `legacy`. Both use fixed commits of nf-core's repositories and the program built from the commit, not a container from Bioconda.

- The tests of both modules pass. The text files and `dmgprof.json` of `legacy` have the checksums that nf-core recorded for its module of the Java tool: 30 of 30 files, in three tests.
- `nf-core modules lint` 4.2.2 finds nothing to complain about in either module.
- nf-core/eager's profile `test`, without genotyping, metagenomics and consensus, run with the Java tool and then with the patch: for its three libraries, the 30 text files and `dmgprof.json` files are the same, and so are MultiQC's table of the damage and its general statistics. The plots are drawn differently, and the log is missing.
- In nf-core's CI, the tests of both modules pass with Docker, Singularity and Conda on x86_64. The containers for ARM were built, but not run.
