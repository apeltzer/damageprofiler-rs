# 0039: The benchmark manifest, and the original tools as native programs

| | |
| --- | --- |
| Status | Accepted on 2026-12-28 |
| Issue | M7-01 |
| Question | Which tools, versions, inputs and commands the benchmark runs, and how the tools are installed on macOS |
| Code | [`benchmarks/manifest.toml`](../../benchmarks/manifest.toml), [`benchmarks/environments`](../../benchmarks/environments/pixi.toml), [`xtask/src/bench.rs`](../../xtask/src/bench.rs) |
| Evidence | [`benchmarks/trial.md`](../../benchmarks/trial.md) |

## Decided

- **One manifest holds the commands**, for all seven tasks of [PLAN.md](../../PLAN.md), section 11: 46 commands of 12 tools. They are plain lines for `bash`, so the report shows what ran.
- **Every original runs natively on Apple silicon.** None needs the arm64 container that the plan allowed for.
    - Eight come as packages of Bioconda. [pixi](https://pixi.sh) installs them, and its lock file fixes every package with its checksum.
    - bam2prof, ngsBriggs and pmd-mask have no package for this platform. They are built from archives with a checksum, at the commits the validation used where there was one.
- **Versions are those of the golden containers.** `cargo xtask bench check` compares them, and `bench setup` asks each program for its version. Java, Python and R are of the same series as in the containers, and not the same build.
- **A command sees only its environment** and the programs of the system: no Homebrew, no settings of the user.
- **Every command of an original names its counterpart**: the command of this tool that does the same job, what has to be the same in both outputs, and what cannot be matched.
- **Work before the run is written down in two kinds.** `prepare` is what the tool itself needs, such as an index; it is timed, and shown apart. `given` is a table that both sides are handed; it is not timed.
- **`cargo xtask bench try` runs every command once** on 4,233 real reads and checks that the files are there.

## Found while trying the commands

Each of these would have given a wrong figure or a failed run:

- **mapDamage leaves its statistics out without an error** when the R library gam is missing, and the package for this platform does not ask for it. The environment adds it, and `setup` checks mapDamage's R libraries.
- **metaDMG `pmd` skips paired reads** unless told otherwise. On 587,539 reads of `hg00096-chr20` it wrote 2,002 scores. The command has `-a 0`.
- **metaDMG `getdamage` wants reads grouped by name**, and PyDamage and `bam2prof -meta` want an index. These are `prepare`.
- **pmd-mask compresses at level 9** unless told otherwise. The command asks for 6, the default of zlib.
- **Java uses more than one core**: 1.7 for DamageProfiler 1.1 and 1.15 for 0.4.9, in one run each on the same reads. Both have one thread; Java compiles and frees memory beside it. Wall time and processor time are both to be reported. The other nine originals used one core.

bam2prof is built with libdeflate, as the packages of the other tools are, so that it does not read BAM more slowly than it could.

## Outputs, looked at once

On the small input the pairs that should be the same are: the files of DamageProfiler 1.1 byte for byte, the tables of mapDamage and PMDtools, the reads kept by PMDtools and pmdshodh, those trimmed by bamUtil, and those rescaled by mapDamage from the same table. Comparing every run is M7-04.

## Alternatives

- **Containers for all tools:** they would be timed inside a virtual machine, and most under emulation.
- **Homebrew and pip:** neither fixes the versions of everything below a tool.
- **DamageProfiler with the 1 GB of Bioconda's start script:** kept as a command of its own in T2. The others have 16 GB.

## Open

- Seven of the nine inputs have to be mapped or downloaded first (M7-03).
- The environments are locked for macOS on Apple silicon only, the one machine of the benchmark (OP-14).
- Whether 16 GB are enough for DamageProfiler on `loschbour`, 869.7 million reads, shows in M7-04.
