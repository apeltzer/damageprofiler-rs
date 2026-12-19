# Contributing

Thank you for helping. The scope and order of work are in [PLAN.md](PLAN.md); please read sections 2, 5 and 6 before changing behaviour.

## Ground rules

1. **Expected outputs come from the original tools.** A test that compares against DamageProfiler, mapDamage2 or PMDtools uses output produced by running the pinned version of that tool. Never write expected values by hand and never generate them with an AI.
2. **No silent differences.** If native behaviour differs from an original, add an entry to `docs/deviations.md` with a minimal input that shows it, and say which compatibility mode restores the original behaviour.
3. **Fail loudly.** An option that is accepted must work. Anything unsupported exits with code 3 and names the tool to use instead.
4. **Same output for any thread count.** Counters are integers and merge by addition; floating-point values are computed once from the merged counts.
5. **Credit.** When you implement a published method, add it to [CREDITS.md](CREDITS.md) in the same pull request.

## Development

```sh
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
cargo deny check        # needs cargo-deny
```

CI runs the same commands on Linux x86_64, Linux aarch64 and macOS arm64, and checks that the code builds with the minimum supported Rust version in `Cargo.toml`.

Developer tasks live in the `xtask` crate and run as `cargo xtask <task>`.

## Golden files

Expected output of the original tools lives under `tests/golden/<tool>/<case>/`. A case is a `case.toml` plus its inputs; `expected/` and `provenance.json` are written by the harness, never by hand. An input that the tool should see under another name or in a subdirectory is listed under `[[renamed_inputs]]` with `file` and `name`.

```sh
cargo xtask golden                 # run every case and store the output (needs Docker)
cargo xtask golden damageprofiler  # only cases whose path contains this text
cargo xtask golden --check         # compare against the stored output, fail on any difference
```

The tools run from the containers pinned by digest in `reference-tools/manifest.toml`. The images are built for linux/amd64 and run under emulation on Apple silicon. Logs and plots are not stored, because they contain timestamps and are outside the equivalence rules.

## Data

Real data for tests and benchmarks is named in `data/datasets.toml` and downloaded, never committed. See [docs/datasets.md](docs/datasets.md).

```sh
cargo xtask data fetch             # download and verify the medium tier, about 365 MB
```

## Differential runs on real data

`tests/differential/runs.toml` lists runs of DamageProfiler 1.1 on the downloaded data. Each one is carried out twice, by the Java tool in its pinned container and by `damageprofiler-rs legacy`, with the same arguments and the same path to the input, and the output folders are compared file by file. Then MultiQC, pinned the same way, reads both sets of folders, and what it parsed has to be equal.

```sh
cargo xtask data fetch             # once
cargo xtask differential           # every run, then MultiQC (needs Docker)
cargo xtask differential hg00096   # only runs whose name contains this text
cargo xtask differential --record  # every run, and write tests/differential/record.md
```

Nothing is stored as expected output; the Java tool runs every time. A run that shows a registered deviation says so in `runs.toml` and fails when the difference found is not the one stated. Output folders and the messages of every program are kept in `target/differential` until the next invocation. After a change to `runs.toml`, write the record again and commit it.

The workflow `.github/workflows/originals.yml` runs this and `cargo xtask golden --check` every night, and on pull requests that change the harness, the runs, the pinned tools or the datasets.

## Benchmark

`cargo xtask bench` times this tool and DamageProfiler 1.1 on two files with hyperfine and compares the result with the last record in `benchmarks/small-history.tsv`. Run `cargo xtask bench --check` before a change to the reading or counting code is merged, and `cargo xtask bench --record` after it, from a clean working tree. [benchmarks/README.md](benchmarks/README.md) says what is measured and how to read it.

## Pull requests

- One issue per pull request where possible. Reference the issue identifier from PLAN.md (for example `M1-03`).
- Add a line to [CHANGELOG.md](CHANGELOG.md) under "Unreleased" for anything a user can observe.
- Say how the change was verified: which original tool and version, which data, which command.
- If AI tools wrote part of the change, say so in the pull request description.

## Reporting bugs in the original tools

If you think you found a bug in DamageProfiler, mapDamage2, PMDtools or another upstream tool:

1. Reproduce it by hand with the original tool on clean data.
2. Rule out this project's code and malformed input as the cause.
3. Reduce it to a minimal example that uses only the upstream tool.
4. Consider contributing a fix.

Only then report it upstream, yourself. Do not file upstream reports automatically, and do not use AI-generated test cases as evidence.

## Issues

Bug reports need the version (`damageprofiler-rs --version`), the exact command, and a small input that shows the problem. A SAM file with a handful of reads is ideal.

## Licence

Contributions are accepted under GPL-3.0-or-later, the licence of the project.
