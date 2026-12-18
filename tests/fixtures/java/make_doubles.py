#!/usr/bin/env python3
"""Writes doubles.txt: the values whose Java formatting is recorded as a golden file.

Inputs only. How Java prints them is never decided here; that comes from running
Format.java in the pinned container through `cargo xtask golden`.

One value per line, as the 16 hexadecimal digits of its bit pattern, so that no
decimal parsing stands between this file and the value.

Usage: python3 make_doubles.py > doubles.txt
"""
import random
import struct
import sys

SEED = 20261221


def bits(x: float) -> str:
    return struct.pack(">d", x).hex()


def main() -> None:
    rng = random.Random(SEED)
    values = []
    add = values.append

    # Special values and the limits of the type.
    for x in [0.0, -0.0, float("nan"), float("inf"), float("-inf"), 5e-324, 2.2250738585072014e-308,
              1.7976931348623157e308, 2.225073858507201e-308]:
        add(x)

    # Where Double.toString changes between plain and scientific notation.
    for x in [1e-3, 1e7]:
        b = struct.unpack(">q", struct.pack(">d", x))[0]
        for step in range(-3, 4):
            add(struct.unpack(">d", struct.pack(">q", b + step))[0])
    for x in [9999999.0, 10000000.0, 10000001.0, 12345678.0, 0.001, 0.0011, 0.00099, 0.000999]:
        add(x)
        add(-x)

    # Counts: DamageProfiler prints them as doubles.
    for n in range(0, 301):
        add(float(n))
    for n in [999, 1000, 99999, 100000, 999999, 1000000, 9999999, 10000000, 10000001, 12300000,
              123456789, 2**31 - 1, 2**31, 2**32, 10**10, 10**15, 2**53 - 1, 2**53, 10**16, 10**17]:
        add(float(n))
    for _ in range(400):
        add(float(rng.randrange(1, 10 ** rng.randrange(1, 17))))

    # Powers of ten and of two.
    for e in range(-30, 31):
        add(float(f"1e{e}"))
        add(float(f"5e{e}"))
    # The JDK prints a power of two with more digits than are needed to tell it from its
    # neighbours (2^-24 is 5.9604644775390625E-8), so all of them over the range that
    # frequencies and counts can reach, and every sixteenth one outside it.
    for e in range(-1074, 1024):
        if -80 <= e <= 90 or e % 16 == 0 or e in (-1074, -1073, -1023, -1022, 1023):
            add(2.0**e)
    for e in range(10, 23):
        add(float(f"1e{e}"))
    # The doubles next to a power of ten.
    for e in range(-10, 26):
        b = struct.unpack(">q", struct.pack(">d", float(f"1e{e}")))[0]
        for step in (-1, 1):
            add(struct.unpack(">d", struct.pack(">q", b + step))[0])

    # Whole numbers from 2^53 up to 2^63: the JDK drops and rounds their last digits.
    for shift in range(1, 12):
        for _ in range(40):
            add(float((rng.getrandbits(52) | 1 << 52) << shift))
    # Binary fractions, which fall exactly half-way between two shorter decimals.
    for _ in range(400):
        n = rng.randrange(1, 61)
        add(rng.randrange(1, 2**min(n, 53)) / 2.0**n)

    # The smallest subnormal numbers, where one decimal digit can be enough.
    for b in list(range(1, 65)) + [202, 2024, 20240]:
        add(struct.unpack(">d", struct.pack(">Q", b))[0])

    # From 2^84 up to 2^85 the JDK now and then leaves the last digit one too low. The
    # first eight are values that a comparison of 1.26 million values turned up.
    for b in [0x453221FA8CFD07F8, 0xC538E00610D65A12, 0x45346AA94EB913D5, 0xC5369D5671B10057,
              0xC53ECF832AEB5309, 0x453E0C5B96F1B448, 0x45372CE67B50EA7D, 0xC53E4BC69DFC9B31]:
        add(struct.unpack(">d", struct.pack(">Q", b))[0])
    for _ in range(120):
        add(struct.unpack(">d", struct.pack(">Q", 0x453 << 52 | rng.getrandbits(52)))[0])
    # A few random values at every binary exponent near that range and in ordinary ranges.
    for e in range(1023 - 70, 1023 + 100):
        for _ in range(3):
            add(struct.unpack(">d", struct.pack(">Q", e << 52 | rng.getrandbits(52)))[0])

    # Frequencies: every k/n with a small denominator, and random ones with large counts.
    for n in range(1, 41):
        for k in range(0, n + 1):
            add(k / n)
    for _ in range(1500):
        n = rng.randrange(1, 10 ** rng.randrange(1, 10))
        add(rng.randrange(0, n + 1) / n)
    # Sums of frequencies, as the misincorporation tables hold them, and values above 1.
    for _ in range(250):
        n = rng.randrange(1, 10**6)
        add(rng.randrange(0, n + 1) / n + rng.randrange(0, n + 1) / n)

    # Ties and near-ties at the sixth decimal place, where %.6f has to round.
    for _ in range(250):
        k = rng.randrange(0, 10**6)
        add((k * 10 + 5) / 10**7)
        add(float(f"0.{k:06d}5"))
        add(float(f"0.{k:06d}4999999"))
        add(float(f"0.{k:06d}5000001"))
    for x in [0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625, 0.0078125, 0.00390625, 0.001953125,
              0.0000005, 0.0000015, 0.0000025, 0.9999995, 0.99999949, 0.99999951, 1.9999995,
              1e-7, 4.9e-7, 5e-7, 5.1e-7, 123456.7890125, 0.1, 0.2, 0.3, 0.7, 1 / 3, 2 / 3]:
        add(x)
        add(-x)

    # Anything at all: random bit patterns, and random values of ordinary size.
    for _ in range(250):
        add(struct.unpack(">d", struct.pack(">Q", rng.getrandbits(64)))[0])
    for _ in range(700):
        add(rng.uniform(-1, 1) * 10 ** rng.randrange(-12, 13))

    seen = set()
    for x in values:
        b = bits(x)
        if b not in seen:
            seen.add(b)
            sys.stdout.write(b + "\n")


if __name__ == "__main__":
    main()
