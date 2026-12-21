#!/usr/bin/env python3
"""Writes the `kinds` fixtures: one set of reads for each kind of library, to check
which kind the damage shows.

Inputs only. Expected outputs are never produced here; they come from running the
original tools through `cargo xtask golden`.

The reads lie on `library.fa`, the reference of `make_library.py`, in which more than half
of the Cs are followed by a G, so that there are many sites in CpG context. They are
single-end, fully matched (CIGAR is one M operation), on both strands, 35 to 70 bases long
(26 to 34 for `ss_none_short`), with MD and NM computed from the reference. Their damage is
drawn on the molecule, the reverse complement of the stored sequence for a reverse-strand
read, at a rate of 0.3 * 0.65^d at distance d from the damaged end:

- double-stranded: C>T from the 5' end, G>A from the 3' end;
- single-stranded: C>T from both ends, and no G>A;
- untreated: at every C or G;
- UDG-half: at the first and the last base, and in CpG context everywhere;
- full UDG: in CpG context only;
- modern: no damage.

A C is in CpG context when the reference has a G after it on the strand of the molecule,
a G when the reference has a C before it, also across the ends of the read. Every base
besides changes C>T or G>A at a rate of 0.002, as a background. There are no other
substitutions.

Usage: python3 make_kinds.py <library.fa> <output directory>
"""
import random
import sys
from pathlib import Path

REF_NAME = "chrL"
N_READS = 8000
SEED = 20261222
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
BACKGROUND = 0.002

# name: (strandedness, treatment, shortest, longest)
KINDS = {
    "ds_none": ("ds", "none", 35, 70),
    "ds_half": ("ds", "half", 35, 70),
    "ds_full": ("ds", "full", 35, 70),
    "ss_none": ("ss", "none", 35, 70),
    "ss_half": ("ss", "half", 35, 70),
    "ss_none_short": ("ss", "none", 26, 34),
    "modern": (None, None, 35, 70),
}


def reverse_complement(bases: str) -> str:
    return "".join(COMPLEMENT[base] for base in reversed(bases))


def md_tag(ref: str, read: str) -> str:
    """MD for an alignment without indels: match run lengths separated by reference bases."""
    out, run = [], 0
    for r, q in zip(ref, read):
        if r == q:
            run += 1
        else:
            out.append(f"{run}{r}")
            run = 0
    out.append(str(run))
    return "".join(out)


def rate(d: int) -> float:
    return 0.3 * 0.65**d


def kept(treatment: str, cpg: bool, terminal: bool) -> bool:
    """Whether a damaged base keeps its damage after the treatment."""
    if treatment == "none":
        return True
    if treatment == "half":
        return cpg or terminal
    return cpg


def damaged(rng, kind, molecule_ref: str, before: str, after: str) -> str:
    strandedness, treatment = kind
    length = len(molecule_ref)
    seq = list(molecule_ref)
    for k, base in enumerate(molecule_ref):
        d5, d3 = k, length - 1 - k
        following = molecule_ref[k + 1] if k + 1 < length else after
        preceding = molecule_ref[k - 1] if k > 0 else before
        p = 0.0
        if strandedness is not None and base == "C":
            cpg = following == "G"
            if kept(treatment, cpg, d5 == 0):
                p += rate(d5)
            if strandedness == "ss" and kept(treatment, cpg, d3 == 0):
                p += rate(d3)
        elif strandedness == "ds" and base == "G":
            if kept(treatment, preceding == "C", d3 == 0):
                p += rate(d3)
        if base in "CG":
            p = 1 - (1 - min(p, 1.0)) * (1 - BACKGROUND)
            if rng.random() < p:
                seq[k] = "T" if base == "C" else "A"
    return "".join(seq)


def main(fasta: Path, outdir: Path) -> None:
    lines = fasta.read_text().splitlines()
    ref = "".join(line for line in lines if not line.startswith(">"))
    outdir.mkdir(parents=True, exist_ok=True)
    for index, (name, (strandedness, treatment, shortest, longest)) in enumerate(KINDS.items()):
        rng = random.Random(SEED + index)
        reads = []
        for i in range(N_READS):
            length = rng.randint(shortest, longest)
            pos = rng.randint(0, len(ref) - length)
            reverse = rng.random() < 0.5
            ref_slice = ref[pos : pos + length]
            left = ref[pos - 1] if pos > 0 else ""
            right = ref[pos + length] if pos + length < len(ref) else ""
            if reverse:
                molecule_ref = reverse_complement(ref_slice)
                before, after = COMPLEMENT.get(right, ""), COMPLEMENT.get(left, "")
            else:
                molecule_ref, before, after = ref_slice, left, right
            molecule = damaged(rng, (strandedness, treatment), molecule_ref, before, after)
            seq = reverse_complement(molecule) if reverse else molecule
            nm = sum(a != b for a, b in zip(ref_slice, seq))
            reads.append((pos, i, 16 if reverse else 0, length, seq, md_tag(ref_slice, seq), nm))
        out = ["@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{REF_NAME}\tLN:{len(ref)}"]
        for pos, i, flag, length, seq, md, nm in sorted(reads):
            out.append(
                f"r{i:04d}\t{flag}\t{REF_NAME}\t{pos + 1}\t37\t{length}M\t*\t0\t0\t"
                f"{seq}\t{'I' * length}\tNM:i:{nm}\tMD:Z:{md}"
            )
        (outdir / f"{name}.sam").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
