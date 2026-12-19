"""SAM text on standard output: CONTIGS reference sequences and READS reads.

Four of five reads fall on a contig drawn evenly from all of them, so nearly
every contig gets a few; the fifth falls on one of the first hundred, which
therefore get many. The reads come in no order.
"""
import random
import sys

contigs, reads = int(sys.argv[1]), int(sys.argv[2])
rng = random.Random(20261219)
out = sys.stdout
out.write("@HD\tVN:1.6\tSO:unsorted\n")
for index in range(contigs):
    out.write(f"@SQ\tSN:contig_{index}\tLN:2000\n")
other = {"A": "C", "C": "T", "G": "A", "T": "G"}
for index in range(reads):
    length = rng.randint(30, 75)
    bases = "".join(rng.choices("ACGT", k=length))
    contig = rng.randrange(100) if rng.random() < 0.2 else rng.randrange(contigs)
    flag = 16 if rng.random() < 0.5 else 0
    position = rng.randint(1, 2000 - length)
    if rng.random() < 0.3:
        at = rng.randrange(length)
        md = f"{at}{other[bases[at]]}{length - at - 1}"
        distance = 1
    else:
        md, distance = str(length), 0
    out.write(
        f"read{index}\t{flag}\tcontig_{contig}\t{position}\t37\t{length}M\t*\t0\t0\t"
        f"{bases}\t{'I' * length}\tNM:i:{distance}\tMD:Z:{md}\n"
    )
