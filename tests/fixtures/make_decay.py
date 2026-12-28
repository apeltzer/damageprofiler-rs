#!/usr/bin/env python3
"""Writes the `decay` fixture: reads on 14 contigs with different amounts of
damage, for the exponential fit of `fit` and for PyDamage.

Inputs only. Expected outputs are never produced here; they come from running
the original tool through `cargo xtask golden`.

The reads are single-end, fully matched, 35 to 70 bases long, on both strands
of contigs of 1,000 bases, with MD and NM. Damage is drawn on the molecule: a C
at distance x from the 5' end is read as T, and a G at distance x from the 3'
end as A, with the probability background + amplitude * (1 - decay)^x. The
table CONTIGS has the numbers of each contig; `none_*` have no amplitude,
`rising` has more C>T further from the end, and `empty` has no reads.

Usage: python3 make_decay.py > decay.sam
"""
import random
import sys

SEED = 20261228
LENGTH = 1000
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
# name, reads, amplitude, decay, background
CONTIGS = [
    ("strong_400", 400, 0.40, 0.30, 0.01),
    ("medium_300", 300, 0.20, 0.30, 0.01),
    ("weak_300", 300, 0.08, 0.40, 0.01),
    ("slow_200", 200, 0.30, 0.10, 0.00),
    ("steep_200", 200, 0.30, 0.90, 0.01),
    ("strong_40", 40, 0.40, 0.30, 0.01),
    ("strong_10", 10, 0.40, 0.30, 0.01),
    ("none_400", 400, 0.0, 0.5, 0.01),
    ("none_200", 200, 0.0, 0.5, 0.05),
    ("none_40", 40, 0.0, 0.5, 0.02),
    ("none_10", 10, 0.0, 0.5, 0.02),
    ("clean_100", 100, 0.0, 0.5, 0.0),
    ("rising", 200, -0.10, 0.20, 0.12),
    ("empty", 0, 0.0, 0.5, 0.0),
]


def reverse_complement(bases):
    return "".join(COMPLEMENT[base] for base in reversed(bases))


def md_tag(ref, read):
    out, run = [], 0
    for r, q in zip(ref, read):
        if r == q:
            run += 1
        else:
            out.append(f"{run}{r}")
            run = 0
    return "".join(out) + str(run)


def main():
    rng = random.Random(SEED)
    out = sys.stdout
    out.write("@HD\tVN:1.6\tSO:coordinate\n")
    for name, *_ in CONTIGS:
        out.write(f"@SQ\tSN:{name}\tLN:{LENGTH}\n")
    for name, reads, amplitude, decay, background in CONTIGS:
        contig = "".join(rng.choice("ACGT") for _ in range(LENGTH))
        lines = []
        for index in range(reads):
            length = rng.randint(35, 70)
            start = rng.randint(0, LENGTH - length)
            reverse = rng.random() < 0.5
            ref = contig[start : start + length]
            molecule = list(reverse_complement(ref) if reverse else ref)
            for i, base in enumerate(molecule):
                distance = {"C": i, "G": length - 1 - i}.get(base)
                if distance is None:
                    continue
                if rng.random() < background + amplitude * (1 - decay) ** distance:
                    molecule[i] = "T" if base == "C" else "A"
            read = "".join(molecule)
            if reverse:
                read = reverse_complement(read)
            nm = sum(r != q for r, q in zip(ref, read))
            fields = [f"{name}_{index}", 16 if reverse else 0, name, start + 1, 37, f"{length}M"]
            fields += ["*", 0, 0, read, "I" * length, f"NM:i:{nm}", f"MD:Z:{md_tag(ref, read)}"]
            lines.append((start, "\t".join(map(str, fields))))
        for _, line in sorted(lines, key=lambda pair: pair[0]):
            out.write(line + "\n")


if __name__ == "__main__":
    main()
