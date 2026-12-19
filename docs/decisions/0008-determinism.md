# 0008: The same output on every platform

| | |
| --- | --- |
| Status | Accepted on 2026-12-19 |
| Issue | M2-08 |
| Question | [PLAN.md](../../PLAN.md), section 10, the row "Determinism": "Same output for 1, 2 and 16 threads and across x86_64 and aarch64". The thread half is tested since M2-01 ([0002](0002-threads.md)); this record is about the platforms. Section 2 also says: "aarch64 is a first-class target." |
| Code | [`clippy.toml`](../../clippy.toml), `std_dev` in [`statistics.rs`](../../crates/damageprofiler-core/src/statistics.rs), [`xtask/src/determinism.rs`](../../xtask/src/determinism.rs), the jobs `output` and `same-output` in [`.github/workflows/ci.yml`](../../.github/workflows/ci.yml) |
| Evidence | The comparison below, and the CI jobs on every pull request |

## Decision

- **Same means the same bytes.** Every file that the program writes, what it prints and its exit code have to be identical on every platform it is built for, not close to each other *(yours)*.
- **Functions whose last digit Rust leaves to the platform are not used.** clippy refuses them in the code of this workspace (`disallowed-methods` in `clippy.toml`): powers, exponentials, logarithms, roots other than the square root, trigonometric and hyperbolic functions, and the conversions between degrees and radians. The one such call in the code, `powi(2)` in a standard deviation, is now a multiplication. A later issue that needs a logarithm or an exponential, as M5 and M6 will, has to bring one whose result is the same everywhere and show it with the test below *(yours)*.
- **`cargo xtask determinism` lists a checksum of everything a run writes.** It runs the release build 914 times: both commands on each of the 74 alignment files of the fixtures, without a reference and with each of the five FASTA files there, `profile --regions` with the five BED files of the fixtures, and eleven runs on 20,000 generated reads with the options that change what is counted. For each run it writes the exit code and a SHA-256 of standard output, standard error and every file. With `--real` it adds 50 runs on the real data of the differential suite, as far as that data has been downloaded.
- **CI runs it on Linux x86_64, Linux aarch64 and macOS arm64 for every pull request**, and fails if the three lists are not identical *(yours, for the time it takes)*.
- **Locally, an x86_64 build run under Rosetta 2 and the arm64 build gave the same list**: 964 runs, the 50 on real data included, and 4,417 files. Nothing that a run writes has changed with this issue: the list of the build before it is the same.

## What can make output differ between platforms

Integers are counted the same way everywhere. What could differ is arithmetic on floating-point numbers, the printing of numbers, and order.

**Functions of the maths library.** The documentation of rustc 1.100.1 marks 33 methods of `f64`, and the same of `f32`, with "Unspecified precision": "The precision of this function is non-deterministic. This means it varies by platform, Rust version, and can even differ within the same execution from one invocation to the next." Among them are `powi`, `powf`, `exp`, `ln`, `log10`, `sin`, `cbrt`, `to_degrees` and `to_radians`. Of `cbrt` it says that it "currently corresponds to the cbrt from libc on Unix and Windows", and the same of `hypot`, so a build for Linux and one for macOS can round them differently. For `sqrt`, `mul_add`, `div_euclid` and `rem_euclid` it says instead: "The result of this operation is guaranteed to be the rounded infinite-precision result." And of addition, subtraction, multiplication and division: "the result is rounded according to the roundTiesToEven direction defined in IEEE 754-2008."

`clippy.toml` refuses the 28 of these methods that stable Rust offers and that are not deprecated, for `f64` and for `f32`. Four more (`erf`, `erfc`, `gamma`, `ln_gamma`) cannot be called on stable Rust, and `abs_sub` is deprecated, so with warnings as errors the build refuses it already. The rule covers the code of this workspace and its tests, not that of the crates it uses.

`min` and `max` "may return either input non-deterministically" when +0.0 and −0.0 are compared. The code uses neither on floating-point numbers; it clamps one number, the share of the work that unpacking is estimated to be, which is turned into an integer and does not reach the output.

**Fused multiplication and addition.** A multiplication and an addition with one rounding can give a different last digit than with two. Rust compiles `a * b + c` as two operations, each rounded, and fuses them only where the code calls `mul_add`. The code does not call it.

**Printing numbers.** No number is printed by the C library's `printf`. `legacy` prints them with Java's formatting, in code of this project ([`java_format.rs`](../../crates/damageprofiler-core/src/java_format.rs)). The tables of `profile` use the formatting of Rust's standard library. Its JSON file is written by `serde_json`, which prints floating-point numbers with the crate `zmij` (1.0.23 at the time of writing). `zmij` has code of its own for x86_64 with SSE2 and for aarch64 with NEON, so the digits of the JSON file come from different code on the two architectures. The lists compare 201 of these files.

**Order.** Rows whose order came from a hash map with a random seed, or from which thread finished first, would differ between two runs on the same machine. The tests since M2-01 compare runs with 1, 2, 3 and 16 threads, and the list above includes runs with four threads.

**Width and byte order.** The three platforms of CI are 64-bit and little-endian. A 32-bit or big-endian build was not made.

## What was changed

`std_dev` in `statistics.rs` squared the distance of each length from the mean with `powi(2)`. That code is reached only when the exact sums do not fit into 128 bits, which takes more than 10^12 reads of megabase length, so no output so far came from it. It now multiplies the distance by itself, so that the rule has no exception.

Four test files and a unit test used `powi` or `log2` to compute values to compare with. They now multiply, shift integers, or take the exponent from the bits of the number. Clippy runs on the tests too (`--all-targets`).

## The test

`cargo xtask determinism` builds the release binary, or takes the one given with `--binary`, and writes the list to `target/determinism/checksums.tsv` or to the path given with `--out`. A line is the run, what is described, and the exit code or the checksum, separated by tabs:

```text
profile -i tests/fixtures/bam/basic.sam.gz  exit  0
profile -i tests/fixtures/bam/basic.sam.gz  stdout  e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855
profile -i tests/fixtures/bam/basic.sam.gz  stderr  a09ae79bc9bc1df2e27f4fce6df2ca899fb4e50dccd0e9e5843d14b283d23e42
profile -i tests/fixtures/bam/basic.sam.gz  file composition.tsv  9f1481cf250118b1177f31c411eacd498d956ad7ec09e953d9ac942005fc75fa
profile -i tests/fixtures/bam/basic.sam.gz  file counts.tsv  99c5d8e76c4554f331e4c7f42cc03f03124c79085819a03469c824b559cc6518
```

Paths in the runs are relative and the output folders are numbered, so that the list does not depend on where the repository lies. The output folders and the messages stay in `target/determinism/out`, to look at what differs when a checksum does.

Of the 964 runs, 496 end with exit code 0 and 468 with exit code 2, an input error. Most of these were given a FASTA file that does not belong to the reads; the others are CRAM files and files without `MD` tags given no reference, and fixtures damaged on purpose. For them the list compares the messages and the exit code. The 914 runs take about four seconds on the machine below, after the build.

In CI, the job `output` runs the list on each of the three platforms and keeps it with the output folders for seven days. The job `same-output` compares the three lists and fails if they differ, showing the lines that do.

## The comparison

On an Apple M3 Max with macOS 27.2.1 and rustc 1.100.1, the build for `aarch64-apple-darwin` and a build for `x86_64-apple-darwin`, run under Rosetta 2, each ran the 964 runs. The two lists are identical, 7,310 lines. The build of the commit before this issue, which has M2-07, gives the same list as this build.

In CI, on the pull request of this issue, the lists of Linux x86_64, Linux aarch64 and macOS arm64 were identical, 914 runs and 6,685 lines each, and identical to the list of the Mac without the runs on real data. The three jobs took one to two minutes each, the build included.

## Not done

- **macOS on an Intel processor.** x86_64 was run under Rosetta 2 on Apple silicon, not on an Intel Mac, and in CI on Linux.
- **Windows**, 32-bit and big-endian platforms: not built. The plan does not release for them.
- **The release binaries of M8-07.** The plan names static Linux binaries, which may be linked differently from the builds tested here. The test should run on the binaries that are released.
- **Real data in CI.** The runs on real data need the downloaded datasets and were compared locally only.
- **Functions in dependencies.** The ban does not reach crates that this workspace uses. The plan names `argmin` and `statrs` for the fits of M5; that issue has to show that their numbers are the same everywhere, or not use them.
