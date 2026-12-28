#!/usr/bin/env python3
"""Writes trim.sam: reads on library.fa in every shape that matters when the
ends of reads are masked or clipped. Their names say what is special about
them, and their MD and NM tags are right.

Reads whose CIGAR strings have = and X are in trim_equal.sam, because bamUtil
ends with an error when it is to clip them.
"""

import pathlib
import random

here = pathlib.Path(__file__).parent
random.seed(58)
lines = (here / "library.fa").read_text().splitlines()
name, reference = lines[0][1:].split()[0], "".join(lines[1:]).upper()

PAIRED, PROPER, UNMAPPED, REVERSE, MATE_REVERSE = 1, 2, 4, 16, 32
FIRST, LAST, SECONDARY, SUPPLEMENTARY = 64, 128, 256, 2048
out = ["@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{name}\tLN:{len(reference)}"]
reads = []


def read(title, cigar, flag=0, start=None, mate=0, template=0, tags=True, scored=True, bases=True):
    operations, digits = [], ""
    for letter in cigar:
        if letter.isdigit():
            digits += letter
        else:
            operations.append((int(digits), letter))
            digits = ""
    if start is None:
        start = random.randrange(200, len(reference) - 400)
    at, sequence, md, run, distance = start, "", "", 0, 0
    for length, operation in operations:
        if operation in "M=X":
            for base in reference[at : at + length]:
                shown = base
                if operation == "X" or operation == "M" and random.random() < 0.15:
                    shown = random.choice([b for b in "ACGT" if b != base])
                sequence += shown
                if shown == base:
                    run += 1
                else:
                    md, run, distance = f"{md}{run}{base}", 0, distance + 1
            at += length
        elif operation in "IS":
            sequence += "".join(random.choice("ACGT") for _ in range(length))
            distance += length if operation == "I" else 0
        elif operation == "D":
            md, run, distance = f"{md}{run}^{reference[at:at + length]}", 0, distance + length
            at += length
        elif operation == "N":
            at += length
    scores = "".join(chr(33 + random.randrange(2, 42)) for _ in sequence) if scored else "*"
    if not bases:
        sequence = scores = "*"
    fields = [title, flag, name, start + 1, 37, cigar, "=" if mate else "*", mate, template]
    line = "\t".join(map(str, [*fields, sequence, scores]))
    if tags:
        line += f"\tNM:i:{distance}\tMD:Z:{md}{run}"
    reads.append((start, line + "\tRG:Z:one"))


SHAPES = {
    "plain": "40M",
    "short": "5M",
    "tiny": "2M",
    "clip_left": "2S38M",
    "clip_long": "12S28M",
    "clip_right": "38M4S",
    "hard_left": "6H34M",
    "hard_both": "1H2S30M1S2H",
    "insertion": "2M3I35M",
    "insertion_late": "35M2I3M",
    "insertion_first": "3I30M",
    "deletion": "3M4D34M",
    "deletion_late": "34M4D3M",
    "skip": "4M50N36M",
    "both": "2S2M1I2M3D20M2D1M2I2M2S",
    "padded": "3M2P1I30M",
    "inner": "3S1M30I1M3S",
}
for title, cigar in SHAPES.items():
    for strand, flag in (("forward", 0), ("reverse", REVERSE)):
        read(f"{title}_{strand}", cigar, flag)

# Pairs: fragments of 200, 42 and 40 bases from both strands, read by 40.
for length in (200, 42, 40):
    for strand in ("forward", "reverse"):
        start = random.randrange(200, len(reference) - 400)
        end = start + length - 40
        left, right = (FIRST, LAST) if strand == "forward" else (LAST, FIRST)
        both = PAIRED | PROPER
        title = f"pair_{length}_{strand}"
        read(title, "40M", both | MATE_REVERSE | left, start, end + 1, length)
        read(title, "40M", both | REVERSE | right, end, start + 1, -length)
# The alignment ends where the fragment does, and three bases are clipped.
start = 1000
read("pair_through", "40M3S", PAIRED | PROPER | MATE_REVERSE | FIRST, start, start + 1, 40)
read("pair_through", "3S40M", PAIRED | PROPER | REVERSE | LAST, start, start + 1, -40)
read("pair_improper", "40M", PAIRED | MATE_REVERSE | FIRST, 1100, 1120, 0)
read("pair_unknown", "40M", PAIRED | PROPER | MATE_REVERSE, 1200, 1201, 40)

read("secondary", "2H38M", SECONDARY)
read("supplementary", "4M", SUPPLEMENTARY)
read("unscored", "40M", scored=False)
read("no_bases", "40M", SECONDARY, bases=False)
read("no_tags", "40M", tags=False)

reads.sort(key=lambda read: read[0])
out += [line for _, line in reads]
out.append("unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tTTTTAAAACC\tIIIIIIIIII")
out.append("unmapped_reverse\t20\t*\t0\t0\t*\t*\t0\t0\tTTTTAAAACC\t*")
(here / "trim.sam").write_text("\n".join(out) + "\n")

reads.clear()
read("equal_forward", "3=1X30=1X4=")
read("equal_reverse", "3=1X30=1X4=", REVERSE)
reads.sort(key=lambda read: read[0])
out[2:] = [line for _, line in reads]
(here / "trim_equal.sam").write_text("\n".join(out) + "\n")
