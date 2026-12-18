#!/usr/bin/env python3
"""Writes edit_distances.txt: lists of edit distances whose table rows Java orders.

Inputs only. The order comes from running EditDistances.java in the pinned container
through `cargo xtask golden`.

One case per line: distance x count items, one read after the other.

Usage: python3 make_edit_distances.py > edit_distances.txt
"""
import random
import sys

SEED = 20261219


def main() -> None:
    rng = random.Random(SEED)
    cases = ["", "0x1", "5x2", "0x3 2x1 0x1"]
    # Few reads: the hash set has 16 slots and distances from 16 on share slots.
    for _ in range(150):
        cases.append(" ".join(f"{rng.randint(0, 60)}x1" for _ in range(rng.randint(1, 11))))
    # Every distance up to a limit, with more reads than distances.
    for top in list(range(1, 40)) + [50, 64, 65, 100, 130, 200, 300]:
        for reads in (1, 3, 40):
            items = [f"{d}x{rng.randint(1, reads)}" for d in range(top + 1) if rng.random() < 0.9]
            rng.shuffle(items)
            cases.append(" ".join(items))
    # Sparse distances, also large ones.
    for _ in range(150):
        top = rng.choice([20, 100, 1000, 100000])
        items = [f"{rng.randint(0, top)}x{rng.randint(1, 30)}" for _ in range(rng.randint(1, 80))]
        cases.append(" ".join(items))
    # Many reads, few distances: the set's table is much larger than the map's.
    for reads in (1000, 20000, 300000):
        for _ in range(5):
            cases.append(" ".join(f"{d}x{rng.randint(1, reads)}" for d in range(rng.randint(1, 25))))
    sys.stdout.write("\n".join(cases) + "\n")


if __name__ == "__main__":
    main()
