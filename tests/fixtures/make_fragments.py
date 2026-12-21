#!/usr/bin/env python3
"""Writes `downstream/fragments.fa`: 500 fragments of 30 to 80 random bases,
without damage, for gargammel's deamSim to put damage on.

Inputs only. Expected outputs are never produced here; they come from running the
original tools through `cargo xtask golden`.

Usage: python3 make_fragments.py <output file>
"""
import random
import sys

rng = random.Random(20261221)
with open(sys.argv[1], "w") as out:
    for index in range(500):
        length = rng.randint(30, 80)
        bases = "".join(rng.choices("ACGT", k=length))
        out.write(f">fragment{index}\n{bases}\n")
