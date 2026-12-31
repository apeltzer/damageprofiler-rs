# Installing

The program needs nothing else: no Java, R or Python, and no samtools to read BAM or CRAM files. The tutorials use samtools to merge files and to look at reads.

## A program ready to run

Each [release](https://github.com/apeltzer/damageprofiler-rs/releases) has an archive for each of these systems:

| System | Processor | Archive ends in |
| --- | --- | --- |
| Linux with glibc 2.17 or later | Intel or AMD | `x86_64-unknown-linux-gnu.tar.gz` |
| Linux with glibc 2.17 or later | ARM | `aarch64-unknown-linux-gnu.tar.gz` |
| macOS 11 or later | Apple | `aarch64-apple-darwin.tar.gz` |
| macOS 11 or later | Intel | `x86_64-apple-darwin.tar.gz` |

Every common Linux distribution since CentOS 7 has such a glibc. Alpine Linux has none; build the program there [from source](#from-source).

Download the archive and `SHA256SUMS` into one folder. Then check the archive, unpack it and copy the program to a folder in your `PATH`:

```sh
sha256sum --check --ignore-missing SHA256SUMS      # on macOS: shasum -a 256 --check --ignore-missing SHA256SUMS
tar -xzf damageprofiler-rs-*.tar.gz
mkdir -p ~/.local/bin
cp damageprofiler-rs-*/damageprofiler-rs ~/.local/bin/
damageprofiler-rs --version
```

The programs are not signed with an Apple certificate. If macOS refuses to start one that a browser downloaded, run `xattr -d com.apple.quarantine ~/.local/bin/damageprofiler-rs`.

## With Conda or a container

The package is in [Bioconda](https://anaconda.org/bioconda/damageprofiler-rs), for Linux and macOS, on Intel or AMD and on ARM or Apple processors:

```sh
conda install -c conda-forge -c bioconda damageprofiler-rs
```

It can be installed next to the package of the Java tool, `damageprofiler`.

These containers have the package in them. They are the ones of the [nf-core modules](https://github.com/nf-core/modules/tree/master/modules/nf-core/damageprofilerrs):

| Processor | Container for Docker or Podman |
| --- | --- |
| Intel or AMD | `community.wave.seqera.io/library/damageprofiler-rs:1.0.0--92e8e4a7af14b3e5` |
| ARM | `community.wave.seqera.io/library/damageprofiler-rs:1.0.0--34e5608cf6b013be` |

```sh
docker run --rm -v "$PWD:$PWD" -w "$PWD" \
    community.wave.seqera.io/library/damageprofiler-rs:1.0.0--92e8e4a7af14b3e5 \
    damageprofiler-rs profile -i sample.bam -o results/
```

## With Cargo

This builds the released version. It needs [Rust](https://rustup.rs) 1.91 or later and a C compiler, on Linux or macOS.

```sh
cargo install damageprofiler-rs --locked
```

`cargo install` puts the program into `~/.cargo/bin`, which the installation of Rust adds to the `PATH`.

## From source

This builds the current state of the repository. It needs Git, Rust 1.91 or later and a C compiler.

```sh
git clone https://github.com/apeltzer/damageprofiler-rs.git
cd damageprofiler-rs
cargo install --path crates/damageprofiler-rs --locked
damageprofiler-rs --version
```

## In place of DamageProfiler

A copy or link of the program with the name `damageprofiler` takes the command line of DamageProfiler 1.1:

```sh
ln -s damageprofiler-rs "$(dirname "$(command -v damageprofiler-rs)")/damageprofiler"
damageprofiler -i sample.bam -r reference.fa -o results/
```

This is the same as `damageprofiler-rs legacy`. Leave the link out if the Java tool is installed under that name.
