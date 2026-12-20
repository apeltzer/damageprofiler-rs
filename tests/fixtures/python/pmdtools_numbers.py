# Prints fractions the way PMDtools 0.60 writes them: str(round(x, 5)) in the
# table of --deamination, str(round(x, 4)) in that of --platypus, and for
# --first the fraction and the standard error sqrt(f * (1 - f) / n) as print()
# writes a float, nan where it has no value. Run by `cargo xtask golden`
# inside the PMDtools container, so the result is that of the same Python.
#
# Input: two whole numbers per line, separated by a tab: a count and the
# count it is a share of (tests/fixtures/r/ratios.txt).
# Output: the two numbers as given and the four texts, separated by tabs;
# - where a text has no value: a total of 0, or a share above one.
import math
import sys

print("count\tof\tdeamination\tplatypus\tfirst\tstandard_error")
for line in open(sys.argv[1]):
    a, b = line.split()
    a, b = int(a), int(b)
    if b > 0:
        f = 1.0 * a / b
        deamination = str(round(f, 5))
        platypus = str(round(f, 4))
        # A share above one is not a frequency; --first never has one.
        se = math.sqrt((f * (1.0 - f)) / b) if f <= 1.0 else "-"
    else:
        f = float("nan")
        deamination = platypus = "-"
        se = float("nan")
    if f == 0.0:
        se = float("nan")
    print("%d\t%d\t%s\t%s\t%s\t%s" % (a, b, deamination, platypus, f, se))
