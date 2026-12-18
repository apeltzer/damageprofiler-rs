#!/usr/bin/env python3
"""Writes lengths.txt: read-length distributions whose statistics the Java tool's code computes.

Inputs only. The statistics and the hash-map order come from running LengthStatistics.java
in the pinned container through `cargo xtask golden`.

One case per line: "forward|reverse". Each side lists length x count items in the order in
which the lengths are first seen in the input file.

Usage: python3 make_lengths.py > lengths.txt
"""
import random
import sys

SEED = 20261218


def side(rng, lengths, count):
    lengths = list(lengths)
    rng.shuffle(lengths)
    return " ".join(f"{length}x{count(length)}" for length in lengths)


def bell(rng, centre, width, reads):
    """Counts that fall off around a centre, at least one."""
    def count(length):
        return max(1, round(reads * 2.718281828 ** (-((length - centre) / width) ** 2)))
    return count


def main() -> None:
    rng = random.Random(SEED)
    cases = []

    # No reads, one read, one strand only.
    cases += ["|", "45x1|", "|45x1", "45x1|45x1", "45x2|", "30x1 31x1|", "100x1|30x1"]

    # A few lengths with small counts: collisions in a table of 16 slots.
    for _ in range(300):
        def few():
            return side(rng, rng.sample(range(20, 200), rng.randint(0, 14)), lambda _: rng.randint(1, 6))
        cases.append(few() + "|" + few())

    # Fragment length distributions as libraries have them: every length in a range.
    for _ in range(90):
        def library():
            low = rng.randint(15, 40)
            high = low + rng.randint(5, 260)
            reads = rng.choice([3, 30, 300, 3000])
            return side(rng, range(low, high + 1), bell(rng, rng.randint(low, high), rng.randint(5, 60), reads))
        cases.append(library() + "|" + library())

    # Sparse lengths over a wide range, also beyond 65,535 where Java mixes the hash bits.
    for top in [1000, 5000, 70000, 200000, 3000000]:
        for _ in range(16):
            def sparse():
                return side(rng, rng.sample(range(20, top), rng.randint(1, 120)), lambda _: rng.randint(1, 50))
            cases.append(sparse() + "|" + sparse())

    # Many lengths in one slot: nine or more make Java enlarge a small table early, and turn
    # the slot into a tree in a large one.
    for modulus in [16, 32, 64, 128, 256]:
        for _ in range(24):
            def crowded():
                slot = rng.randint(1, modulus - 1)
                same = [slot + modulus * k for k in rng.sample(range(1, 40), rng.randint(7, 14))]
                others = rng.sample(range(20, 600), rng.randint(0, 70))
                return side(rng, sorted(set(same + others)), lambda _: rng.randint(1, 9))
            cases.append(crowded() + "|" + crowded())

    # Many reads: rounding in the running sums becomes visible in the last digits.
    for reads in [2000, 20000, 60000]:
        for _ in range(8):
            def deep():
                low = rng.randint(20, 35)
                high = low + rng.randint(60, 200)
                return side(rng, range(low, high + 1), bell(rng, rng.randint(low, high), rng.randint(10, 50), reads))
            cases.append(deep() + "|" + deep())

    sys.stdout.write("\n".join(cases) + "\n")


if __name__ == "__main__":
    main()
