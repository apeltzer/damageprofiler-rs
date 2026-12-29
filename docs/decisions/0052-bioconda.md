# 0052: A recipe for Bioconda, tried with Bioconda's own tool

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-08 |
| Question | How the program gets into Bioconda, and from where the container comes |
| Code | [`contrib/bioconda`](../../contrib/bioconda), [`bioconda.yml`](../../.github/workflows/bioconda.yml), `recipe` in [`xtask/src/release.rs`](../../xtask/src/release.rs) |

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
- Not tried: macOS on Intel. Bioconda's own CI will build it.
