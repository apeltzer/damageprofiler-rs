#!/bin/bash
# Runs the MCMC of mapDamage 2.2.3 twenty times with each of four settings on
# the recorded tables of the golden case mapdamage/simulated, and writes the
# posterior summaries of all runs to runs.tsv next to this script, and the mean
# and the standard deviation over the runs of the probabilities that a
# substitution is damage to correct_prob.tsv. The file
# dnacomp_genome.csv has the shares of the bases in simulated.fa. mapDamage
# sets no seed, so another recording gives other numbers, and `cargo xtask
# golden` cannot check them. Takes about an hour with 8 runs at a time.
#
# Usage: tests/fixtures/mcmc/record.sh WORKING_DIRECTORY [RUNS_AT_A_TIME]
set -euo pipefail
work=$(mkdir -p "$1" && cd "$1" && pwd)
at_a_time=${2:-8}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
# As in reference-tools/manifest.toml.
export image=quay.io/biocontainers/mapdamage2@sha256:079bce0ad68ed508d204002bb897b83862d9d6f7ba2bbca62841bdab5e0d1742
export work

one() {
    setting=$1 run=$2
    shift 2
    folder=$setting-$run
    [ -s "$work/$folder/Stats_out_MCMC_correct_prob.csv" ] && return
    docker run --rm --network none --platform linux/amd64 --user "$(id -u):$(id -g)" \
        -e HOME=/tmp -v "$work:/work" -w /work "$image" \
        mapDamage --stats-only -r simulated.fa -d "$folder" "$@" > "$work/$folder.log" 2>&1
}
export -f one

cp "$root/tests/fixtures/simulated.fa" "$work"
list=$work/list
: > "$list"
for run in $(seq 20); do
    while read -r setting options; do
        mkdir -p "$work/$setting-$run"
        cp "$root"/tests/golden/mapdamage/simulated/expected/*.txt \
            "$here/dnacomp_genome.csv" "$work/$setting-$run"
        # Without a blank at the end, which xargs would take as a sign that
        # the next line belongs to this one.
        echo "$setting $run${options:+ $options}" >> "$list"
    done << 'SETTINGS'
jukes-cantor --jukes-cantor
hky85
diff-hangs --jukes-cantor --diff-hangs
var-disp --jukes-cantor --var-disp
SETTINGS
done
xargs -P "$at_a_time" -L 1 bash -c 'one "$@"' _ < "$list"

python3 - "$work" > "$here/runs.tsv" << 'PYTHON'
import csv, pathlib, sys
print("setting", "run", "parameter", "mean", "sd", "acceptance", "q2.5", "q50", "q97.5", sep="\t")
options = {
    "jukes-cantor": ["--jukes-cantor"],
    "hky85": [],
    "diff-hangs": ["--jukes-cantor", "--diff-hangs"],
    "var-disp": ["--jukes-cantor", "--var-disp"],
}
first = ["Theta", "DeltaD", "DeltaS", "Lambda"]
columns = {
    "jukes-cantor": [*first, "LogLik"],
    "hky85": [*first, "Rho", "LogLik"],
    "diff-hangs": [*first, "LambdaRight", "LogLik"],
    "var-disp": [*first, "LambdaDisp", "LogLik"],
}
for setting in options:
    for run in range(1, 21):
        path = pathlib.Path(sys.argv[1], f"{setting}-{run}", "Stats_out_MCMC_iter_summ_stat.csv")
        rows = {row.pop(""): row for row in csv.DictReader(open(path))}
        # That the run was one of this setting.
        log = pathlib.Path(sys.argv[1], f"{setting}-{run}.log").read_text().splitlines()[0]
        assert log.split(f" -d {setting}-{run}")[1].split() == options[setting], log
        assert list(rows["Mean"]) == columns[setting], f"{setting}-{run}"
        for name in rows["Mean"]:
            values = [rows[key][name] for key in ["Mean", "Std.", "Acceptance ratio", "2.5%", "50%", "97.5%"]]
            print(setting, run, name, *values, sep="\t")
PYTHON

python3 - "$work" > "$here/correct_prob.tsv" << 'PYTHON'
import csv, pathlib, statistics, sys
print("setting", "position", "C>T", "C>T_sd", "G>A", "G>A_sd", sep="\t")
for setting in ["jukes-cantor", "hky85", "diff-hangs", "var-disp"]:
    tables = []
    for run in range(1, 21):
        path = pathlib.Path(sys.argv[1], f"{setting}-{run}", "Stats_out_MCMC_correct_prob.csv")
        tables.append(list(csv.DictReader(open(path))))
    for rows in zip(*tables, strict=True):
        assert len({row["Position"] for row in rows}) == 1
        numbers = []
        for column in ["C.T", "G.A"]:
            values = [float(row[column]) for row in rows]
            numbers += [f"{statistics.mean(values):.7f}", f"{statistics.stdev(values):.7f}"]
        print(setting, rows[0]["Position"], *numbers, sep="\t")
PYTHON
