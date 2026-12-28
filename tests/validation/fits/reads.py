#!/usr/bin/env python3
"""The parts of the simulation that gargammel does not do.

    reads.py reference OUT.fa               a random genome of 1,000,000 bases
    reads.py differ IN.fa.gz SHARE SEED     fragments of fragSim, of whose bases
                                            SHARE become one of the other three,
                                            as differences between the sample
                                            and the reference
    reads.py sam REF.fa IN.fa.gz            the fragments as SAM, at the places
                                            that fragSim cut them from
"""
import gzip
import random
import sys

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def fasta(handle):
    name, parts = None, []
    for line in handle:
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(parts)
            name, parts = line[1:].strip(), []
        else:
            parts.append(line.strip())
    if name is not None:
        yield name, "".join(parts)


def reference(path):
    rng = random.Random(1)
    bases = "".join(rng.choices("ACGT", [0.3, 0.2, 0.2, 0.3], k=1_000_000))
    with open(path, "w") as out:
        out.write(">chr1\n")
        for start in range(0, len(bases), 60):
            out.write(bases[start : start + 60] + "\n")


def differ(fragments, share, seed):
    rng = random.Random(seed)
    for name, read in fasta(gzip.open(fragments, "rt")):
        bases = [
            rng.choice("ACGT".replace(base, "")) if rng.random() < share else base for base in read
        ]
        print(f">{name}\n{''.join(bases)}")


def sam(reference, fragments):
    contigs = dict(fasta(open(reference)))
    # metaDMG takes no other order than by name.
    print("@HD\tVN:1.6\tSO:unsorted\tGO:query")
    for name, bases in contigs.items():
        print(f"@SQ\tSN:{name}\tLN:{len(bases)}")
    for index, (name, read) in enumerate(fasta(gzip.open(fragments, "rt"))):
        contig, strand, start, end = name.split(":")[:4]
        ref = contigs[contig][int(start) : int(end)]
        if strand == "-":
            read = read.translate(COMPLEMENT)[::-1]
        assert len(read) == len(ref), name
        tag, run, different = [], 0, 0
        for expected, base in zip(ref, read):
            if expected == base:
                run += 1
            else:
                tag.append(f"{run}{expected}")
                run = 0
                different += 1
        fields = [f"r{index}", 0 if strand == "+" else 16, contig, int(start) + 1, 37]
        fields += [f"{len(read)}M", "*", 0, 0, read, "I" * len(read)]
        print(*fields, f"NM:i:{different}", f"MD:Z:{''.join(tag)}{run}", sep="\t")


if __name__ == "__main__":
    command, *rest = sys.argv[1:]
    if command == "reference":
        reference(*rest)
    elif command == "differ":
        differ(rest[0], float(rest[1]), int(rest[2]))
    else:
        sam(*rest)
