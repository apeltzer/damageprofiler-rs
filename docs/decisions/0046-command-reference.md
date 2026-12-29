# 0046: The command reference comes from what the program prints

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-02 |
| Question | How the reference of all options stays that of the program |
| Code | [`xtask/src/docs.rs`](../../xtask/src/docs.rs), job `docs` in [`ci.yml`](../../.github/workflows/ci.yml) |

## Decided

- **`cargo xtask docs` runs the program and reads its `--help`.** The alternative was to read the definition of the command line in the code, for which the program would have to become a library as well.
- **Every word has to arrive.** The generator counts the words of the help and of the page, and fails if the page lacks one. A form of help text that it does not know can therefore not be dropped unseen.
- **The pages are committed**, so that they can be read on GitHub and a change of an option shows in the pull request. `cargo xtask docs --check` fails in CI if they are out of date.
- **`legacy` is shown as it is.** Its help is written by hand, in the form of DamageProfiler's options.
- **The pictures are SVG files** of what `-h` prints in a terminal of 100 columns, with the program's own bold and underlined text. They need no terminal program or browser to make and are the same on every platform.

## Changed in the program

`-h` and `--help` now break lines at the width of the terminal, or at 100 columns without one. Before, lines had up to 300 characters and terminals broke them within words. This is the feature `wrap_help` of clap and adds the crate `terminal_size` and what it needs.
