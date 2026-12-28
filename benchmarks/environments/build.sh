#!/bin/bash
# Builds one of the tools that have no package for macOS on Apple silicon, from
# the sources that benchmarks/manifest.toml pins. `cargo xtask bench setup` runs
# this in the environment `built`; the program goes to OUT/bin.
#
# Usage: build.sh NAME SOURCES OUT
set -euo pipefail
name=$1 sources=$2 out=$3
jobs=6
mkdir -p "$out/bin" "$out/src"
unpack() { mkdir -p "$2" && tar -xf "$sources/$1" -C "$2" --strip-components 1; }
rpath=-Wl,-rpath,$CONDA_PREFIX/lib

case $name in
bam2prof)
    # Its Makefile clones the newest htslib, samtools and libgab; here they are
    # pinned. htslib gets libdeflate, which the packages of the other tools have
    # too: without it, reading BAM is slower than it has to be.
    unpack bam2prof.tar.gz "$out/src"
    unpack htslib.tar.bz2 "$out/src/lib/htslib"
    unpack samtools.tar.bz2 "$out/src/lib/samtools"
    unpack libgab.tar.gz "$out/src/lib/libgab"
    # On a disk that ignores case this file is taken for the C++ header <version>.
    mv "$out/src/lib/libgab/gzstream/version" "$out/src/lib/libgab/gzstream/version.txt"
    export CPATH=$CONDA_PREFIX/include LIBRARY_PATH=$CONDA_PREFIX/lib
    cd "$out/src/lib"
    (cd htslib && ./configure CC="$CC" --with-libdeflate)
    make -C htslib -j "$jobs" libhts.a
    make -C samtools -j "$jobs" HTSDIR=../htslib CC="$CC" libst.a bedidx.o
    make -C libgab CXX="$CXX -std=c++11" libgab.a
    make -C libgab/gzstream CXX="$CXX"
    make -C ../src CXX="$CXX -std=c++11 $rpath" bam2prof \
        LDFLAGS="-L$CONDA_PREFIX/lib -lgsl -lcurl -lgslcblas -llzma -lbz2 -lz -ldeflate -lcrypto -lpthread"
    cp ../src/bam2prof "$out/bin/"
    ;;
ngsbriggs)
    unpack ngsbriggs.tar.gz "$out/src"
    cd "$out/src"
    make -j "$jobs" HTSSRC=systemwide CPPFLAGS="-I$CONDA_PREFIX/include" \
        LDFLAGS="-L$CONDA_PREFIX/lib $rpath"
    cp ngsbriggs "$out/bin/"
    ;;
pmd-mask)
    # Built by the same Rust compiler as damageprofiler-rs, with its own lock file.
    unpack pmd-mask.tar.gz "$out/src"
    # It is built inside the folder of this repository, but is not part of it.
    printf '\n[workspace]\n' >> "$out/src/Cargo.toml"
    cargo build --release --locked --manifest-path "$out/src/Cargo.toml" --target-dir "$out/target"
    cp "$out/target/release/pmd-mask" "$out/bin/"
    ;;
*)
    echo "no recipe for $name" >&2
    exit 2
    ;;
esac
