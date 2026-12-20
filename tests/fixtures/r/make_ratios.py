#!/usr/bin/env python3
"""Writes ratios.txt: the fractions whose printing by R is recorded as a golden file.

Inputs only. How R prints them is never decided here; that comes from running
write_table.R in the pinned mapDamage container through `cargo xtask golden`.

mapDamage 2.2.3 writes 5pCtoT_freq.txt and 3pGtoA_freq.txt with R's write.table,
and every number in them is a count divided by a count. So each line is two
whole numbers, the count of a substitution and the count of the reference base,
separated by a tab.

Usage: python3 make_ratios.py > ratios.txt
"""
import random

SEED = 20261220


def main() -> None:
    rng = random.Random(SEED)
    pairs = []
    add = pairs.append

    # Small counts, every fraction of them: the frequencies of small inputs.
    for b in range(1, 121):
        for a in range(0, b + 1):
            add((a, b))
    # A count with no reference base under it: 0 / 0, which R makes NaN and
    # mapDamage then 0.
    add((0, 0))

    # Counts of real data: up to a billion.
    for _ in range(2000):
        b = rng.randint(121, 10**9)
        a = rng.randint(0, b)
        add((a, b))
    # Damage frequencies of real data: a few percent of large counts.
    for _ in range(1500):
        b = rng.randint(1000, 10**8)
        a = rng.randint(0, b // 10)
        add((a, b))

    # Small frequencies, where R may switch to scientific notation.
    for k in range(1, 13):
        for m in (1, 2, 3, 7, 9, 11, 13, 17, 99, 101):
            for a in (1, 2, 3, 5, 7, 9, 13):
                add((a, m * 10**k))
                add((a, m * 10**k + 1))
                add((a, m * 10**k - 1))

    # Fractions just below a power of ten, which round up at 15 digits. The
    # counts stay below 2^53, so that both sides read them exactly.
    for k in range(1, 16):
        add((10**k - 1, 10**k))
        add((10**k - 1, 10**(k + 1)))
        add((1, 10**k + 1))
        add((1, 10**k - 1))

    # Fractions with 2^16 to 2^24 below them: exact values with 16 or more
    # significant digits, some of which end in a 5 just after the 15th.
    for e in range(16, 25):
        b = 2**e
        for _ in range(300):
            add((rng.randint(b // 10, b), b))
        for a in range(b // 10 + 1, b // 10 + 200, 2):
            add((a, b))

    seen = set()
    for a, b in pairs:
        if (a, b) in seen:
            continue
        seen.add((a, b))
        print(f"{a}\t{b}")


if __name__ == "__main__":
    main()
