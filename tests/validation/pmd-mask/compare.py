"""One line of results.tsv: how many reads have the same bases and qualities."""

import re
import sys

masked, given, swapped, library, threshold, strand, left, right = sys.argv[1:]


def reads(path):
    with open(path) as lines:
        return [line.rstrip("\n").split("\t")[:11] for line in lines if line[0] != "@"]


theirs, ours, turned = reads(masked), reads(given), reads(swapped)
assert [r[:9] for r in theirs] == [r[:9] for r in ours] == [r[:9] for r in turned]
plain = [bool(re.fullmatch(r"\d+M", read[5])) for read in theirs]
same = [a == b for a, b in zip(theirs, ours)]
turned = [a == b for a, b in zip(theirs, turned)]
# Reads on the reverse strand agree with the lengths the other way round.
best = turned if strand == "-" else same
print(
    library, threshold, strand, left, right,
    sum(plain),
    sum(s for s, p in zip(same, plain) if p),
    sum(s for s, p in zip(turned, plain) if p),
    len(plain) - sum(plain),
    sum(b for b, p in zip(best, plain) if not p),
    sep="\t",
)
