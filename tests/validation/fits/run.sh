#!/bin/bash
# Simulates reads with known damage with gargammel 1.3.1, and fits them with
# this tool, mapDamage, ngsBriggs, metaDMG and PyDamage. Writes next to this
# script the summary file of `profile` for each scenario of scenarios.tsv, and
# the estimates of all tools to results.tsv. See docs/decisions/0031-validation-of-the-fits.md.
#
# mapDamage sets no seed, so another run gives slightly other numbers for it.
# Needs Docker, samtools and python3, and the network to build ngsBriggs.
#
# Usage: tests/validation/fits/run.sh WORKING_DIRECTORY
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
work=$(mkdir -p "$1" && cd "$1" && pwd)
export here work
export tool=$root/target/release/damageprofiler-rs
# As in reference-tools/manifest.toml.
image() { python3 -c 'import sys, tomllib
tool = tomllib.load(open(sys.argv[1], "rb"))["tools"][sys.argv[2]]
print(tool["image"] + "@" + tool["digest"])' "$root/reference-tools/manifest.toml" "$1"; }
gargammel=$(image deamsim) mapdamage=$(image mapdamage) metadmg=$(image metadmg) pydamage=$(image pydamage)
export gargammel mapdamage metadmg pydamage
(cd "$root" && cargo build --release --locked --quiet)
docker build --quiet --tag damageprofiler-rs-ngsbriggs - < "$here/ngsbriggs.Dockerfile"

within() {
    docker run --rm --network none --platform "${platform:-linux/amd64}" --user "$(id -u):$(id -g)" \
        -e HOME=/tmp -v "$work:/work" -w /work "$@"
}
scenario() {
    set -euo pipefail
    name=$1 reads=$2 nick=$3 lambda=$4 delta_d=$5 delta_s=$6 differ=$7 seed=$8
    cd "$work"
    within "$gargammel" fragSim -n "$reads" --seed "$seed" --loc 4.1 --scale 0.35 -m 35 -M 150 \
        -o "$name.cut.fa.gz" reference.fa
    python3 "$here/reads.py" differ "$name.cut.fa.gz" "$differ" "$((seed + 1))" | gzip > "$name.other.fa.gz"
    within "$gargammel" deamSim --seed "$((seed + 2))" -damage "$nick,$lambda,$delta_d,$delta_s" \
        -o "$name.fa.gz" "$name.other.fa.gz"
    python3 "$here/reads.py" sam reference.fa "$name.fa.gz" > "$name.sam"
    samtools sort -o "$name.bam" "$name.sam"
    samtools index "$name.bam"

    "$tool" profile -i "$name.bam" -r reference.fa --window 15 -o "$name.ours"
    cp "$name.ours/damageprofiler-rs.json" "$here/$name.json"
    within "$pydamage" pydamage -o "$name.pydamage" analyze -w 12 -p 1 -f "$name.bam"
    within "$metadmg" sh -c "metaDMG-cpp getdamage -p 12 -r 0 -n 2 -o $name $name.sam &&
        metaDMG-cpp dfit $name.bdamage.gz --lib ds --showfits 0 --out $name.metadmg"
    platform=$(docker image inspect --format '{{.Os}}/{{.Architecture}}' damageprofiler-rs-ngsbriggs) \
        within damageprofiler-rs-ngsbriggs ngsbriggs -f reference.fa -m nb "$name.bam" 2> "$name.ngsbriggs"
    within "$mapdamage" mapDamage -i "$name.bam" -r reference.fa -d "$name.mapdamage" --jukes-cantor
}
export -f within scenario

python3 "$here/reads.py" reference "$work/reference.fa"
samtools faidx "$work/reference.fa"
tail -n +2 "$here/scenarios.tsv" | xargs -P 6 -L 1 bash -c 'scenario "$@" > "$work/$1.log" 2>&1 || { echo "$1 failed, see $work/$1.log" >&2; exit 255; }' _
python3 "$here/collect.py" "$work" "$here/scenarios.tsv" > "$here/results.tsv"
