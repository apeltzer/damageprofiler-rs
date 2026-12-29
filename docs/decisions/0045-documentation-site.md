# 0045: The site is docs/ as it is, and its tutorials are run

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-01 |
| Question | How the documentation is built, and how the tutorials stay true |
| Code | [`mkdocs.yml`](../../mkdocs.yml), [`website/hooks.py`](../../website/hooks.py), [`xtask/src/tutorials.rs`](../../xtask/src/tutorials.rs), job `docs` in [`ci.yml`](../../.github/workflows/ci.yml) |

## Decided

- **MkDocs Material**, as [PLAN.md](../../PLAN.md) proposed (OP-16). Its developers support it until 5 May 2027 and name Zensical as its successor, which reads the same `mkdocs.yml`. The versions are pinned, so the site can be built after that date; moving to Zensical is a task for 2027. The alternative was mdBook, a single program without Python.
- **One set of pages** for GitHub and the site. Links are relative. Those that leave `docs/` are turned into links to GitHub when the site is built.
- **A broken link or anchor ends the build.** Headings get the anchors that GitHub gives them.
- **No request to other servers** from the pages: no fonts from Google, no counters.
- **The tutorials are run.** `cargo xtask tutorials` runs each block of commands and compares what it prints, byte for byte, with the block below it. Only the output is checked: whoever changes it has to read the sentences around it.
- **Small public data**: files of nf-core below 0.5 MB each, and simulated reads of this repository where no such file exists, for UDG-half, full UDG and single-stranded libraries. There is no small public metagenome either, so that tutorial merges three files and says so.
- **Decision records and research notes are on the site but not in its navigation**, since pages link to them.

## Not done

The site is not online. GitHub Pages has to be switched on in the settings of the repository. After that the workflow [`site.yml`](../../.github/workflows/site.yml) puts it there when started by hand.
