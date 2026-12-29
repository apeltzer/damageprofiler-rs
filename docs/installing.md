# Installing

There is no release yet, so the program has to be built. That needs Git and [Rust](https://rustup.rs) 1.91 or later, on Linux or macOS.

```sh
git clone https://github.com/apeltzer/damageprofiler-rs.git
cd damageprofiler-rs
cargo install --path crates/damageprofiler-rs --locked
damageprofiler-rs --version
```

`cargo install` puts the program into `~/.cargo/bin`, which the installation of Rust adds to the `PATH`.

Nothing else is needed: no Java, R or Python, and no samtools to read BAM or CRAM files. The tutorials use samtools to merge files and to look at reads.

## In place of DamageProfiler

A copy or link of the program with the name `damageprofiler` takes the command line of DamageProfiler 1.1:

```sh
ln -s ~/.cargo/bin/damageprofiler-rs ~/.cargo/bin/damageprofiler
damageprofiler -i sample.bam -r reference.fa -o results/
```

This is the same as `damageprofiler-rs legacy`. Leave the link out if the Java tool is installed under that name.
