#!/bin/sh
# Writes `downstream/<case>/misincorporation.txt`: the table that
# `profile --emit mapdamage-2.2.3` writes for the inputs of the recorded
# mapDamage case of that name, run as mapDamage was, in a folder that holds
# the inputs under the same names. gargammel reads them in the golden cases
# `mapdamage2prof/*-ours` and `deamsim/*-ours`, and
# `crates/damageprofiler-rs/tests/downstream.rs` checks that `profile` still
# writes them.
#
# Inputs only. Expected outputs are never produced here; they come from
# running the original tools through `cargo xtask golden`.
#
# Usage, from the repository root:
#   cargo build --release && sh tests/fixtures/make_downstream.sh target/release/damageprofiler-rs
set -eu
binary=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
fixtures=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
# The case, its input and reference, and the option of `profile` for mapDamage's
# `-Q 20`, if it has that.
for case in library:library.sam:library.fa: two-refs:two_refs.sam:two_refs.fa: \
  qualities-q20:qualities_scored.sam:ref1.fa:20; do
  name=${case%%:*}
  rest=${case#*:}
  sam=${rest%%:*}
  rest=${rest#*:}
  fasta=${rest%%:*}
  baseq=${rest#*:}
  mkdir "$work/$name"
  cp "$fixtures/$sam" "$fixtures/$fasta" "$work/$name/"
  (cd "$work/$name" && "$binary" profile --emit mapdamage-2.2.3 -i "$sam" -r "$fasta" \
    ${baseq:+--min-baseq "$baseq"} -o out --no-plots --no-report 2>/dev/null)
  mkdir -p "$fixtures/downstream/$name"
  cp "$work/$name/out/compat/mapdamage/results_${sam%.sam}/misincorporation.txt" \
    "$fixtures/downstream/$name/misincorporation.txt"
done
