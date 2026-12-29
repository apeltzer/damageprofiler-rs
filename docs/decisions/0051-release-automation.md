# 0051: A tag builds a draft, and people publish it

| | |
| --- | --- |
| Status | Accepted on 2026-12-29 |
| Issue | M8-07 |
| Question | How binaries, checksums and the packages for crates.io are made |
| Code | [`release.yml`](../../.github/workflows/release.yml), [`xtask/src/release.rs`](../../xtask/src/release.rs) |

## Decided

- **A tag such as `v1.0.0` makes a draft of a release** on GitHub, with four archives, `SHA256SUMS` and the section of the changelog. A maintainer looks at it and publishes it. The same workflow runs, without the draft, on pull requests that touch it.
- **Nothing is uploaded to crates.io by a workflow.** A version number can be used there only once, and the first upload of a package has to be made by a person anyway. The workflow builds both packages as crates.io would get them and stops before the upload. The alternative was an upload from the workflow, which would need a key in the repository or a trust setting on crates.io.
- **An own workflow instead of cargo-dist**, which PLAN.md named. The builds are few lines, and the checks below would have had to be added to what cargo-dist generates.
- **Linux programs are linked with glibc 2.17**, in the manylinux2014 image, pinned by digest. They run on every common distribution since CentOS 7, but not on Alpine. The plan was static programs with musl; they were built first and are slower, see below.
- **macOS programs need macOS 11**, on Apple silicon and Intel. They are not signed with an Apple certificate, which costs a yearly fee; the installation page says what to do if macOS refuses one.
- **The programs in the archives are the ones tested**: each is unpacked and run on every fixture with `cargo xtask determinism`, and the four lists of checksums have to be the same.
- **Each archive has the licences** of the libraries in the program and of Rust's standard library. They ask for it. The noodles packages have no licence file, so a copy of the one in their repository is in `contrib/licences`. A new library without one stops the build.
- **`cargo xtask release check --tag` refuses a release** if a version differs from the tag, the changelog has no dated section, or a page still says that there is no release.
- **The packages leave out the tests**, which need the fixtures of the repository.

## Measured

Processor time of `cargo xtask regression` for one million reads on GitHub's machines, against an ordinary build on the same machine:

| Command | Static with musl, x86_64 | Static with musl, aarch64 | glibc 2.17, x86_64 | glibc 2.17, aarch64 |
| --- | ---: | ---: | ---: | ---: |
| `legacy` | +3 % | +1 % | +1 % | 0 % |
| `profile` | +7 % | 0 % | -1 % | 0 % |
| `profile`, 4 threads | +8 % | +1 % | -1 % | 0 % |
| `profile`, tables of mapDamage | +6 % | +1 % | +1 % | 0 % |
| `profile`, table of PMDtools | +3 % | -1 % | -2 % | -1 % |
| `score` | +29 % | +11 % | -1 % | +2 % |
| `rescale` | +37 % | +21 % | 0 % | +1 % |
| `trim` | +43 % | +24 % | -1 % | 0 % |

The programs for glibc 2.17 ran in the images of CentOS 7, Debian 10, Rocky Linux 8 and Ubuntu 24.04.

`cargo install` from crates.io does not see the build settings of this repository. On an Apple M3 Max, a build without them takes at most 7 % longer and writes the same files.

## Not tested

The last job, which makes the draft, runs only for a tag. Its first run will be that of the first release, or of a `1.0.0-rc.1` before it.
