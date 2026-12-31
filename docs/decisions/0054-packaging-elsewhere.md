# 0054: This repository has the Rust program only

| | |
| --- | --- |
| Status | Accepted on 2026-12-31. Changes [0052](0052-bioconda.md) and [0053](0053-nf-core.md) |
| Issue | None; asked for by the maintainer after M8-10 |
| Question | Where the Bioconda recipe, the nf-core modules and the patch for nf-core/eager are kept |

## Decided

- **Code for Bioconda and nf-core is kept in their repositories only.** Both have it now or review it. A copy here has to be changed after every review there, and it was out of date after the first one.
- **Removed:** `contrib/bioconda`, `contrib/nf-core`, their two workflows, `cargo xtask release recipe` and `docs/nf-core.md`.
- **`contrib/licences/noodles.txt` stays.** The archives of a release contain it, and Bioconda's recipe takes it from the sources under this path.
- **The documentation still names the package, its containers and the modules**, with links to them.

## What is lost

- CI no longer builds the package, and no longer runs nf-core/eager with both programs. The text files and `dmgprof.json` of `legacy` are still compared with those of the Java tool by the tests and by `cargo xtask differential`.
- The patch for nf-core/eager had not been submitted. It is in the [history](https://github.com/apeltzer/damageprofiler-rs/tree/ebbde5e2d715d538a48a9258d45678c51c95bc06/contrib/nf-core/eager.patch).
