#!/usr/bin/env python3
"""The estimates of the other tools as one table. Usage: collect.py WORK SCENARIOS"""
import csv
import glob
import gzip
import re
import sys

work, scenarios = sys.argv[1:]
print("scenario", "tool", "parameter", "estimate", "lower", "upper", sep="\t")
for scenario in csv.DictReader(open(scenarios), delimiter="\t"):
    name = scenario["name"]
    path = f"{work}/{name}.mapdamage/Stats_out_MCMC_iter_summ_stat.csv"
    rows = {row.pop(""): row for row in csv.DictReader(open(path))}
    names = {"Theta": "theta", "DeltaD": "delta_d", "DeltaS": "delta_s", "Lambda": "lambda"}
    for theirs, ours in names.items():
        print(name, "mapdamage", ours, *(rows[k][theirs] for k in ["Mean", "2.5%", "97.5%"]), sep="\t")
    text = open(f"{work}/{name}.ngsbriggs").read()
    names = {"lambda": "lambda", "delta": "delta_d", "delta_s": "delta_s", "nu": "nick"}
    for theirs, ours in names.items():
        found = re.search(rf"\b{theirs}: (\S+) \(([^,]+),([^)]+)\)", text)
        print(name, "ngsbriggs", ours, *(found.groups() if found else ["NA"] * 3), sep="\t")
    (path,) = glob.glob(f"{work}/{name}.metadmg*.gz")
    row = next(csv.DictReader(gzip.open(path, "rt"), delimiter="\t"))
    for theirs, ours in {"A": "amplitude", "q": "decay", "c": "background"}.items():
        print(name, "metadmg", ours, row[theirs], "NA", "NA", sep="\t")
    row = next(csv.DictReader(open(f"{work}/{name}.pydamage/pydamage_results.csv")))
    amplitude = float(row["damage_model_pmax"]) - float(row["damage_model_pmin"])
    print(name, "pydamage", "amplitude", f"{amplitude:.3f}", "NA", "NA", sep="\t")
    for theirs, ours in {"damage_model_p": "decay", "damage_model_pmin": "background", "pvalue": "p_value"}.items():
        print(name, "pydamage", ours, row[theirs], "NA", "NA", sep="\t")
