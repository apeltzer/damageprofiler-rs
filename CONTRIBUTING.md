# Contributing

Thank you for helping. The scope and order of work are in [PLAN.md](PLAN.md); please read sections 2, 5 and 6 before changing behaviour.

## Ground rules

1. **Expected outputs come from the original tools.** A test that compares against DamageProfiler, mapDamage2 or PMDtools uses output produced by running the pinned version of that tool. Never write expected values by hand and never generate them with an AI.
2. **No silent differences.** If native behaviour differs from an original, add an entry to `docs/deviations.md` with a minimal input that shows it, and say which compatibility mode restores the original behaviour.
3. **Fail loudly.** An option that is accepted must work. Anything unsupported exits with code 3 and names the tool to use instead.
4. **Same output for any thread count.** Counters are integers and merge by addition; floating-point values are computed once from the merged counts. What depends on the order of the input, such as which read is named first in a message, goes through the ordered part of a `Counter` (`damageprofiler_core::pool`) and never into a sum. A new counter or message gets a case in `tests/threads_do_not_change_the_result.rs`. Whatever is counted per group of reads (`profile --by`, `legacy -s`) is held to one more rule: a group has the counts of a run on its reads alone, in whichever form its counters are kept and however the threads shared them. `tests/groups_of_reads.rs` checks that, and a new key or a new sum per group gets a case there. The same goes for a run that counts only some of the reads (`--subsample`, `--max-reads`): it gives what a run on a file with those reads alone gives, which `tests/fewer_reads.rs` checks.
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

Expected output of the original tools lives under `tests/golden/<tool>/<case>/`. A case is a `case.toml` plus its inputs; `expected/` and `provenance.json` are written by the harness, never by hand. An input that the tool should see under another name or in a subdirectory is listed under `[[renamed_inputs]]` with `file` and `name`. `--check` compares bytes, unless the case has a `tolerance` for numbers whose last digits depend on the processor. With `unordered = true` the lines after the first are sorted before they are stored or compared, for a tool whose order changes from run to run. `unsteady_columns` names columns of a comma-separated table that `--check` leaves out, for numbers that the processor changes by more than that.

```sh
cargo xtask golden                 # run every case and store the output (needs Docker)
cargo xtask golden damageprofiler  # only cases whose path contains this text
cargo xtask golden --check         # compare against the stored output, fail on any difference
```

The tools run from the containers pinned by digest in `reference-tools/manifest.toml`. The images are built for linux/amd64 and run under emulation on Apple silicon. Logs and plots are not stored, because they contain timestamps and are outside the equivalence rules.

## Documentation

The site is `docs/` as it is, built by MkDocs Material from `mkdocs.yml`. The pages also have to read well on GitHub, so links are relative; `website/hooks.py` turns those that leave `docs/` into links to GitHub. A broken link or anchor ends the build.

```sh
pip install -r website/requirements.txt    # in a virtual environment
mkdocs serve                               # the site on http://127.0.0.1:8000
mkdocs build --strict                      # what CI runs, into target/site
cargo xtask docs                           # write docs/commands from the program's help and docs/json from the schemas
cargo xtask tutorials                      # run every command of docs/tutorials and compare the output (needs samtools)
cargo xtask tutorials --write              # put the new output into the pages; read the text around it again
```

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

The workflow `.github/workflows/originals.yml` runs this and `cargo xtask golden --check` every night, and on pull requests that change the harness, the runs, the golden cases or their inputs, the pinned tools or the datasets.

## More than 2^31 records

`cargo xtask scale` gives `profile`, `legacy --compat fixed` and `legacy` the records of `jk2067` 17,141 times over, as one BAM stream on standard input: 2,147,510,185 records, more than a signed 32-bit integer counts. Every count in the output has to be that many times the count for a single copy, every frequency has to be the same, and peak memory must not grow. Nothing of that size is written to disk, and the Java tool is not run.

```sh
cargo xtask data fetch jk2067               # once
cargo xtask scale --threads 16              # three runs of a few minutes each
cargo xtask scale --copies 200              # a short trial; --copies is not accepted with --record
cargo xtask scale --threads 16 --record     # and write tests/scale/record.md
```

The run takes too long for every pull request. `crates/damageprofiler-core/tests/counts_beyond_two_to_the_31.rs` is the part that runs with the tests: it multiplies the counters of a small input and checks the files written from them. Run `cargo xtask scale` after a change to the counters, to how records are read or handed to threads, or to how the files are written, and commit the record.

## Speed

Two tools say where the time goes. Neither runs in CI, since their figures depend on the machine.

```sh
cargo bench -p damageprofiler-benches                         # the parts on their own, a few minutes
cargo bench -p damageprofiler-benches -- walk                 # only the walks
cargo run --release -p damageprofiler-core --example phases -- reads.bam native   # one pass over a file, step by step
```

The benchmarks are in `benches/benches/kernels.rs`: walking an alignment and counting it for reads of 50, 100 and 5,000 bases, reference bases from an `MD` tag, decoding BAM records, and the summary statistics of `legacy`. They work on made-up reads and a fixture, so they need no download. The `phases` example takes a BAM file and one of `inflate`, `raw`, `record`, `resolve-native`, `resolve-htsjdk`, `native` and `dp11`; each does what the one before it does and one step more, so the differences are the cost of the steps. With `sizes` it prints what the first megabyte of records says about the file: the packed bytes and bases of a record, and the share of the work that unpacking is estimated to be, by which a run with several threads divides them.

The benchmark against the original tools is described by `benchmarks/manifest.toml`: tools, inputs and the command of each tool for each task. It runs on macOS with Apple silicon only. [docs/decisions/0039-benchmark-manifest.md](docs/decisions/0039-benchmark-manifest.md) says why.

```sh
cargo xtask bench check         # validate the manifest; the tests do this too
cargo xtask bench list t6       # the commands of one task
cargo xtask bench setup         # install the original tools into data/cache/benchmarks, about 8 GB
cargo xtask bench prepare tu7   # make an input from its downloads; without a name, all of them
cargo xtask bench try           # run every command once on a small input
cargo xtask bench run t6        # time the commands of one task, into benchmarks/results; needs hyperfine 2
```

A change made for speed has to leave every file as it was. Compare the output folders of the build before and after on real data, for both commands and more than one number of threads, and say in the pull request what was compared and what was measured. [docs/decisions/0007-speed.md](docs/decisions/0007-speed.md) has the figures that later ones are held against.

## The same output on every platform

Every file the program writes has to be the same, byte for byte, on Linux and macOS, on x86_64 and aarch64. `cargo xtask determinism` runs the release build on every fixture and on generated reads and lists a SHA-256 of every file, message and exit code. CI makes the list on Linux x86_64, Linux aarch64 and macOS arm64 for every pull request and compares them.

```sh
cargo xtask determinism                                      # 3,561 runs, a few seconds after the build
cargo xtask determinism --real --out arm64.tsv               # and the runs on downloaded real data
cargo xtask determinism --binary path/to/damageprofiler-rs --out other.tsv   # another build
diff arm64.tsv other.tsv
```

On a Mac with Apple silicon, an x86_64 build runs under Rosetta 2: `rustup target add x86_64-apple-darwin`, then `cargo build --release -p damageprofiler-rs --target x86_64-apple-darwin`, and give `target/x86_64-apple-darwin/release/damageprofiler-rs` to `--binary`. When the lists differ, the output folders and messages are in `target/determinism/out`, and those of the runs on real data in `target/determinism/real/out`, numbered in the order of the list. CI keeps them for seven days with each list.

Floating-point methods whose precision Rust leaves open, such as `powi`, `exp` and `ln`, are refused by clippy (`clippy.toml`). Code that needs one has to bring a version whose result is the same everywhere and show it with this test; [docs/decisions/0008-determinism.md](docs/decisions/0008-determinism.md) says why.

## Releasing

A tag starts the workflow `release.yml`, which builds and checks the program for four platforms and makes a draft of a release. Publishing the draft and uploading to crates.io are done by hand, because neither can be taken back: crates.io never gives a version number out twice.

1. Look for new releases of the original tools ([docs/upstream-versions.md](docs/upstream-versions.md)), and make the pictures again with `cargo xtask screenshots`.
2. Set the version in `Cargo.toml`, `crates/damageprofiler-rs/Cargo.toml` and `benches/Cargo.toml`, and run `cargo check`, which updates `Cargo.lock`. The tests of the nf-core modules record the version too: `contrib/nf-core/test.sh --update-snapshot`.
3. In `CHANGELOG.md`, put `## 1.0.0 - 2027-01-31`, with the version and the date, under "Unreleased". That section becomes the text of the release.
4. For the first release, take "no release" out of `README.md`, `docs/index.md` and `docs/installing.md`.
5. `cargo xtask release check --tag v1.0.0` names what is still missing. Merge the pull request.
6. Tag the merge: `git tag -a v1.0.0 -m v1.0.0`, then `git push origin v1.0.0`.
7. When the workflow is done, look at the draft on GitHub, download the archive for your machine and run the program.
8. Upload the packages from the tagged commit: `cargo login`, then `cargo publish --locked -p damageprofiler-core -p damageprofiler-rs`.
9. Publish the draft on GitHub.
10. For Bioconda, run `cargo xtask release recipe`. The first time, copy `target/bioconda/recipes/damageprofiler-rs` into a fork of [bioconda-recipes](https://github.com/bioconda/bioconda-recipes) and open a pull request; the container of BioContainers follows by itself. Later versions are proposed there by Bioconda's bot. A change of the recipe goes into `contrib/bioconda` too.
11. For nf-core, once Bioconda has the package: copy `contrib/nf-core/modules` into a fork of [nf-core/modules](https://github.com/nf-core/modules), put the version into both `environment.yml`, let `nf-core modules containers` make the containers and fill them in, record the tests again and open a pull request. After that, `contrib/nf-core/eager.patch` can be proposed to nf-core/eager.

If the workflow fails, nothing has been published: delete the tag, fix the problem and tag again. A version with a hyphen, such as `1.0.0-rc.1`, becomes a pre-release. To build the archives without a release, start the workflow by hand; they are kept with the run for 30 days.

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
