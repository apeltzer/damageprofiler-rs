#!/usr/bin/env python3
"""Writes rescale.sam and rescale.csv: reads on library.fa that show how
mapDamage 2.2.3 rescales base qualities, and a table of probabilities in which
no two numbers are alike, so that a mixed-up end or column shows.

The reads have many C>T and G>A. Their names say what is special about them.
"""

import pathlib
import random

here = pathlib.Path(__file__).parent
random.seed(57)
lines = (here / "library.fa").read_text().splitlines()
name, reference = lines[0][1:].split()[0], "".join(lines[1:]).upper()

with open(here / "rescale.csv", "w") as table:
    table.write('"","Position","C.T","G.A"\n')
    for number, place in enumerate([*range(1, 13), *range(-12, 0)], 1):
        c_to_t, g_to_a = (round(random.random() ** 2, 12) for _ in range(2))
        table.write(f'"{number}",{place},{c_to_t},{g_to_a}\n')

out = [
    "@HD\tVN:1.6\tSO:unsorted",
    f"@SQ\tSN:{name}\tLN:{len(reference)}",
    "@SQ\tSN:other\tLN:1000",
]
PAIRED, UNMAPPED, REVERSE, MATE_REVERSE, FIRST, LAST = 1, 4, 16, 32, 64, 128


def quality():
    return chr(33 + random.choice([0, 1, 2, 8, 15, 22, 27, 30, 33, 37, 40, 41, 60, 93]))


def read(title, cigar, flag=0, mate=("*", 0), tags="", scored=True):
    operations, digits = [], ""
    for letter in cigar:
        if letter.isdigit():
            digits += letter
        else:
            operations.append((int(digits), letter))
            digits = ""
    start = at = random.randrange(200, len(reference) - 400)
    bases = ""
    for length, operation in operations:
        if operation in "M=X":
            for base in reference[at : at + length]:
                if operation == "M" and base in "CG" and random.random() < 0.6:
                    base = {"C": "T", "G": "A"}[base]
                elif operation == "M" and random.random() < 0.05:
                    base = random.choice("ACGTN")
                bases += base
            at += length
        elif operation in "IS":
            bases += "".join(random.choice("ACGT") for _ in range(length))
        elif operation in "DN":
            at += length
    other, place = mate
    place = start + 1 + place if other != "*" else 0
    scores = "".join(quality() for _ in bases) if scored else "*"
    fields = [title, flag, name, start + 1, 37, cigar, other, place, 0, bases, scores]
    out.append("\t".join(map(str, fields)) + tags)


SHAPES = {
    "plain": "40M",
    "even": "16M",
    "odd": "9M",
    "two": "2M",
    "clip_left": "7S30M",
    "clip_right": "30M4S",
    "clip_both": "3S25M11S",
    "hard_left": "6H30M",
    "hard_right": "30M5H",
    "insertion": "4M2I30M",
    "insertion_first": "3I30M",
    "insertion_last": "30M3I",
    "deletion": "4M3D30M",
    "deletion_late": "30M2D3M",
    "both": "2S5M2I20M1D6M3S",
    "equal": "3=1M30=2M4=",
}
for title, cigar in SHAPES.items():
    for flag in (0, REVERSE):
        for copy in range(4):
            read(f"{title}_{'reverse' if flag else 'forward'}_{copy}", cigar, flag)
for copy, (flag, mate) in enumerate(
    [
        # Facing each other, each read from both sides.
        (PAIRED | MATE_REVERSE | FIRST, ("=", 60)),
        (PAIRED | MATE_REVERSE | LAST, ("=", 60)),
        (PAIRED | REVERSE | FIRST, ("=", -60)),
        (PAIRED | REVERSE | LAST, ("=", -60)),
        (PAIRED | MATE_REVERSE | FIRST, ("=", 1)),
        (PAIRED | REVERSE | LAST, ("=", -1)),
        # Neither first nor last.
        (PAIRED | MATE_REVERSE, ("=", 60)),
    ]
):
    read(f"facing_{copy}", "40M", flag, mate)
    read(f"facing_clipped_{copy}", "5S30M4S", flag, mate)
for copy, (flag, mate) in enumerate(
    [
        # Starting at the same place, away from each other, on one strand, on
        # two sequences, and without a mate.
        (PAIRED | MATE_REVERSE | FIRST, ("=", 0)),
        (PAIRED | REVERSE | LAST, ("=", 0)),
        (PAIRED | MATE_REVERSE | FIRST, ("=", -60)),
        (PAIRED | REVERSE | LAST, ("=", 60)),
        (PAIRED | FIRST, ("=", 60)),
        (PAIRED | REVERSE | MATE_REVERSE | LAST, ("=", -60)),
        (PAIRED | MATE_REVERSE | FIRST, ("other", 60)),
        (PAIRED | REVERSE | LAST, ("other", -60)),
        (PAIRED | FIRST | 8, ("*", 0)),
    ]
):
    read(f"apart_{copy}", "40M", flag, mate)
read("unscored", "40M", scored=False)
read("tagged", "40M", tags="\tRG:Z:one\tXX:i:7")
out.append("unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tTTTTAAAA\tIIIIIIII\tMR:f:0.5")
(here / "rescale.sam").write_text("\n".join(out) + "\n")
