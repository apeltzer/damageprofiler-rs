#!/usr/bin/env bash
# Runs the profile `test` of nf-core/eager twice, as it is and with eager.patch,
# and compares what the Java DamageProfiler and damageprofiler-rs wrote and what
# MultiQC made of it. Steps after the damage that do not use it are left out.
# Needs git, Java, Nextflow and Docker.
#
#   contrib/nf-core/test-eager.sh
set -euo pipefail

# nf-core/eager, branch dev, on 2026-12-16
commit=22878d55e9cc3d37aae602ac838bb8aced746c0e

here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
work=${NF_CORE_WORK:-$root/target/nf-core}
eager=$work/eager
# With a port in the name, Nextflow does not put eager's registry before it.
image=localhost:5000/damageprofiler-rs:test

cargo build --release --locked --manifest-path "$root/Cargo.toml" -p damageprofiler-rs
mkdir -p "$work/image"
cp "$root/target/release/damageprofiler-rs" "$work/image/"
# Nextflow measures the tasks with `ps`.
docker build --tag "$image" --file - "$work/image" <<'END'
FROM debian:trixie-slim
RUN apt-get update && apt-get install --yes --no-install-recommends procps
COPY damageprofiler-rs /usr/local/bin/
END
echo "process { withName: 'DAMAGEPROFILERRS_LEGACY' { container = '$image' } }" >"$work/image.config"

if [ ! -d "$eager/.git" ]; then
    git clone --quiet --filter=blob:none https://github.com/nf-core/eager.git "$eager"
fi
cd "$eager"
git checkout --quiet --force "$commit"

run() {
    nextflow run . -profile test,docker -c "$work/image.config" -resume --outdir "$work/$1" \
        --run_metagenomics false --run_metagenomics_postprocessing false \
        --run_genotyping false --run_consensus false
}
run java
git apply "$here/eager.patch"
mkdir -p modules/nf-core/damageprofilerrs
cp -R "$here/modules/nf-core/damageprofilerrs/." modules/nf-core/damageprofilerrs/
run rust

cd "$work"
stats=authentication/damageprofiler/stats
# The same files but for the log, and the same content but for the plots
list() { (cd "$1/$stats" && find . -type f ! -name DamageProfiler.log | sort); }
list java >java.files
list rust >rust.files
diff java.files rust.files
diff -r --exclude='*.pdf' --exclude='*.svg' --exclude=DamageProfiler.log "java/$stats" "rust/$stats"
compared=$(grep -c -E '[.](txt|json)$' java.files)
test "$compared" -ge 10
# The same numbers in the report
tables=0
for table in java/multiqc/*data/*damageprofiler*.txt java/multiqc/*data/multiqc_general_stats.txt; do
    diff "$table" "rust/${table#java/}"
    tables=$((tables + 1))
done
test "$tables" -ge 2
echo "nf-core/eager: $compared files and $tables tables of MultiQC are the same with both programs"
