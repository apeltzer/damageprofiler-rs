# 0052: A recipe for Bioconda, tried with Bioconda's own tool

| | |
| --- | --- |
| Status | Accepted on 2026-12-29. In Bioconda since 2026-12-30: [bioconda-recipes #74147](https://github.com/bioconda/bioconda-recipes/pull/74147). Changed on 2026-12-31: the files are no longer kept here ([0054](0054-packaging-elsewhere.md)) |
| Issue | M8-08 |
| Question | How the program gets into Bioconda, and from where the container comes |
| Code | [Bioconda's recipe](https://github.com/bioconda/bioconda-recipes/tree/master/recipes/damageprofiler-rs); until 0054, [`contrib/bioconda`](https://github.com/apeltzer/damageprofiler-rs/tree/ebbde5e2d715d538a48a9258d45678c51c95bc06/contrib/bioconda) |

## Decided

- **The recipe is kept here and is submitted after the first release.** Bioconda builds from the archive of a tag, and there is none yet. `cargo xtask release recipe` puts version and checksum into it.
- **The container is the one of BioContainers**, which is made from every Bioconda package and is what nf-core modules use. The alternative was an image of our own, which would have to be kept up to date beside it.
- **It is built from source**, as Bioconda asks, for Linux and macOS on x86_64 and ARM. The alternative was to repackage the archives of the release.
- **The package has no program with the name `damageprofiler`**, which belongs to the package of the Java tool (OP-04 in PLAN.md). The recipe tests that, so both can be in one environment.
- **The licences of the libraries** are collected by `cargo-bundle-licenses`, as Bioconda's guidelines say. It finds none for noodles, so the copy in `contrib/licences` goes in too.
- **CI builds it as Bioconda does**, with `bioconda-utils`: lint, package, and the container with the tests of the recipe in it. Then the container and a build of the same commit profile the same reads and have to write the same files. It runs on pull requests that touch the recipe or the locked versions.
- **The tests of the recipe make their own input and remove their output.** Bioconda runs them again in the container, without the files of the recipe and as root. The first tries failed on both.

## Checked

- Lint of bioconda-utils 6.1.1: no complaints.
- Package and container on Linux x86_64 and aarch64: in CI, see above.
- Package on macOS with Apple silicon: built and tested by hand with conda-build 26.11.0.
- Package on macOS with Intel: built and tested by Bioconda's CI, and by hand under Rosetta.

## After the release

- **All four packages are in Bioconda.** The upload for Linux on ARM failed at first: several platforms were uploaded at once, and each tried to register the new name. Repeating the job was enough.
- **A build for Intel with the SDK of macOS 27.3 fails.** The `strip` of Conda's tools leaves the string table of the procedural macros misaligned, and macOS 27 does not load them. It works with the SDK 26.5, and Bioconda uses 11.3, so the recipe was not changed. `export CARGO_PROFILE_RELEASE_BUILD_OVERRIDE_STRIP=none` in `build.sh` avoids it.
- **The container of BioContainers was not public on 2026-12-30**: quay.io refused access to `biocontainers/damageprofiler-rs`. The documentation names the containers of the nf-core modules instead.
