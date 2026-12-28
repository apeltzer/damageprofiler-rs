#!/bin/bash
# Whether the fit is right on average: 40 simulations of 100,000 reads with
# the parameters of the scenario `strong`, for samples of whose bases 0, 0.2
# and 1% differ from the reference. Prints for each parameter the mean, how
# many standard errors that is from the truth, and how many of the 95%
# intervals hold it. Takes about two minutes.
#
# Usage: tests/validation/fits/bias.sh WORKING_DIRECTORY     (after run.sh)
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
work=$(mkdir -p "$1" && cd "$1" && pwd)
export here work
export tool=$root/target/release/damageprofiler-rs
gargammel=$(python3 -c 'import sys, tomllib
tool = tomllib.load(open(sys.argv[1], "rb"))["tools"]["deamsim"]
print(tool["image"] + "@" + tool["digest"])' "$root/reference-tools/manifest.toml")
export gargammel
one() {
    set -euo pipefail
    differ=$1 seed=$((1000 + 3 * $2)) name=bias-$1-$2
    cd "$work"
    within() {
        docker run --rm --network none --platform linux/amd64 --user "$(id -u):$(id -g)" \
            -v "$work:/work" -w /work "$gargammel" "$@"
    }
    within fragSim -n 100000 --seed "$seed" --loc 4.1 --scale 0.35 -m 35 -M 150 -o "$name.a.fa.gz" reference.fa
    python3 "$here/reads.py" differ "$name.a.fa.gz" "$differ" "$((seed + 1))" | gzip -1 > "$name.b.fa.gz"
    within deamSim --seed "$((seed + 2))" -damage 0.03,0.4,0.01,0.7 -o "$name.c.fa.gz" "$name.b.fa.gz"
    python3 "$here/reads.py" sam reference.fa "$name.c.fa.gz" > "$name.sam"
    "$tool" profile -i "$name.sam" -r reference.fa --window 15 -o "$name"
    "$tool" fit -i "$name/damageprofiler-rs.json" --jukes-cantor -o "$name"
    rm "$name".*.gz "$name.sam"
}
export -f one
python3 "$here/reads.py" reference "$work/reference.fa"
samtools faidx "$work/reference.fa"
for differ in 0 0.002 0.01; do seq 40 | sed "s/^/$differ /"; done |
    xargs -P 8 -L 1 bash -c 'one "$@" > "$work/bias-$1-$2.log" 2>&1 || { echo "$* failed" >&2; exit 255; }' _
python3 - "$work" << 'PYTHON'
import csv, math, statistics, sys
print("differ", "parameter", "truth", "mean", "standard_errors", "intervals_with_truth", sep="\t")
for differ in ["0", "0.002", "0.01"]:
    truth = {"theta": abs(math.log(1 - float(differ) / 0.75)), "delta_d": 0.01, "delta_s": 0.7, "lambda": 0.4}
    found = {name: [] for name in truth}
    for run in range(1, 41):
        for row in csv.DictReader(open(f"{sys.argv[1]}/bias-{differ}-{run}/fit.tsv"), delimiter="\t"):
            found[row["parameter"]].append([float(row[k]) for k in ["estimate", "lower", "upper"]])
    for name, rows in found.items():
        values = [row[0] for row in rows]
        mean, error = statistics.mean(values), statistics.stdev(values) / math.sqrt(len(values))
        hold = sum(lower <= truth[name] <= upper for _, lower, upper in rows)
        print(differ, name, f"{truth[name]:.5f}", f"{mean:.5f}", f"{(mean - truth[name]) / error:.1f}", hold, sep="\t")
PYTHON
