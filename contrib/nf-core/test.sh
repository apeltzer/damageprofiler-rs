#!/usr/bin/env bash
# Runs the tests of the nf-core modules in a checkout of nf-core/modules, with
# the damageprofiler-rs of this repository instead of a container, and compares
# the files of `legacy` with those recorded for nf-core's module of the Java
# DamageProfiler. Needs git, jq, Java, Nextflow and nf-test.
#
#   contrib/nf-core/test.sh [--update-snapshot]
set -euo pipefail

# nf-core/modules on 2026-12-29
commit=7885e3757ef2044b4a50fdca7b8084d1cde2b4da

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
work=${NF_CORE_WORK:-$root/target/nf-core}
modules=$work/modules
ours=modules/nf-core/damageprofilerrs

cargo build --release --locked --manifest-path "$root/Cargo.toml" -p damageprofiler-rs
export PATH="$root/target/release:$PATH"

if [ ! -d "$modules/.git" ]; then
    git clone --quiet --filter=blob:none --sparse https://github.com/nf-core/modules.git "$modules"
    git -C "$modules" sparse-checkout set modules/nf-core/damageprofiler tests/config
fi
git -C "$modules" checkout --quiet "$commit"
mkdir -p "$modules/$ours"
cp -R "$here/$ours/." "$modules/$ours/"

cd "$modules"
if [ "${1:-}" = --update-snapshot ]; then
    options=(--update-snapshot --clean-snapshot)
else
    options=(--ci)
fi
# This downloads nf-test's plugins, which the two runs below share.
nf-test list "$ours" >/dev/null
# Both modules at once, each with a folder of its own
running=()
for name in legacy profile; do
    NFT_WORKDIR=.nf-test-$name nf-test test "$ours/$name" "${options[@]}" >"$work/$name.log" 2>&1 &
    running+=($!)
done
failed=0
for process in "${running[@]}"; do
    wait "$process" || failed=1
done
cat "$work/legacy.log" "$work/profile.log"
[ "$failed" = 0 ]
if [ "${1:-}" = --update-snapshot ]; then
    for name in legacy profile; do
        cp "$ours/$name/tests/main.nf.test.snap" "$here/$ours/$name/tests/"
    done
fi

# The checksums of the text files and dmgprof.json, by test
checksums() {
    jq -S 'with_entries(select(.key | IN("homo_sapiens - bam", "homo_sapiens - bam - fasta fai",
        "homo_sapiens - bam - header")) | .value = ([.value.content[0] | .. | strings
        | select(test("[.](txt|json):md5,"))] | sort))' "$1"
}
checksums modules/nf-core/damageprofiler/tests/main.nf.test.snap >"$work/java.json"
checksums "$ours/legacy/tests/main.nf.test.snap" >"$work/legacy.json"
test "$(jq '[.[] | length] | add' "$work/java.json")" = 30
diff "$work/java.json" "$work/legacy.json"
echo "legacy: the 30 files recorded for nf-core's module of the Java tool are the same"
