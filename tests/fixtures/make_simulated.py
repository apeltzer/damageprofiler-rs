#!/usr/bin/env python3
"""Writes the `simulated` fixture: reads with damage drawn after the model of
Briggs et al. (2007) for a double-stranded library, simplified, so that a
fit of the model has numbers to work on and the share of C>T among C>T and
G>A changes along the read (the nick frequencies of mapDamage).

Inputs only. Expected outputs are never produced here; they come from running
the original tools through `cargo xtask golden`.

The reference, `simulated.fa` with its index, is one sequence `chrS` of 5,000
random bases. The reads are single-end, fully matched (CIGAR is one M
operation), on both strands, 30 to 70 bases long, with MD and NM computed from
the reference. Each molecule, read 5' to 3', is drawn as follows:

- its overhangs: at each end, a single-stranded part of k bases with
  probability LAMBDA * (1 - LAMBDA)**k (geometric), so a base is in the 5'
  overhang with probability (1 - LAMBDA)**(position + 1);
- a nick at a position drawn uniformly from the double-stranded part;
- C>T with probability DELTA_S in the 5' overhang, G>A with probability
  DELTA_S in the 3' overhang (the C of the other strand), and in the
  double-stranded part C>T with probability DELTA_D before the nick and G>A
  with probability DELTA_D after it;
- before the damage, each base differs from the reference with probability
  DIVERGENCE, to one of the other three bases at random.

The numbers are not meant to be recovered exactly: the model of mapDamage
puts the nick elsewhere, and the overhangs here may overlap in a short
molecule, where the 5' overhang wins.

Usage: python3 make_simulated.py <output directory>
"""
import random
import sys
from pathlib import Path

REF_NAME = "chrS"
REF_LEN = 5000
LINE = 60
N_READS = 2000
SEED = 20261221
LAMBDA = 0.3
DELTA_S = 0.6
DELTA_D = 0.03
DIVERGENCE = 0.004
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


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


def overhang(rng: random.Random) -> int:
    k = 0
    while rng.random() >= LAMBDA:
        k += 1
    return k


def damaged(rng: random.Random, molecule_ref: str) -> str:
    length = len(molecule_ref)
    seq = [
        rng.choice([b for b in "ACGT" if b != base]) if rng.random() < DIVERGENCE else base
        for base in molecule_ref
    ]
    left = min(overhang(rng), length)
    right = min(overhang(rng), length - left)
    double = range(left, length - right)
    nick = rng.choice(double) if len(double) > 0 else left
    for k, base in enumerate(seq):
        if base == "C":
            if k < left:
                p = DELTA_S
            elif k in double and k < nick:
                p = DELTA_D
            else:
                p = 0.0
            if rng.random() < p:
                seq[k] = "T"
        elif base == "G":
            if k >= length - right:
                p = DELTA_S
            elif k in double and k >= nick:
                p = DELTA_D
            else:
                p = 0.0
            if rng.random() < p:
                seq[k] = "A"
    return "".join(seq)


def main(outdir: Path) -> None:
    rng = random.Random(SEED)
    ref = "".join(rng.choice("ACGT") for _ in range(REF_LEN))

    reads = []
    for i in range(N_READS):
        length = rng.randint(30, 70)
        pos = rng.randint(0, REF_LEN - length)
        reverse = rng.random() < 0.5
        ref_slice = ref[pos : pos + length]
        molecule_ref = reverse_complement(ref_slice) if reverse else ref_slice
        molecule = damaged(rng, molecule_ref)
        seq = reverse_complement(molecule) if reverse else molecule
        nm = sum(a != b for a, b in zip(ref_slice, seq))
        reads.append((pos, i, 16 if reverse else 0, length, seq, md_tag(ref_slice, seq), nm))

    lines = ["@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{REF_NAME}\tLN:{REF_LEN}"]
    for pos, i, flag, length, seq, md, nm in sorted(reads):
        lines.append(
            f"read{i:04d}\t{flag}\t{REF_NAME}\t{pos + 1}\t37\t{length}M\t*\t0\t0\t"
            f"{seq}\t{'I' * length}\tNM:i:{nm}\tMD:Z:{md}"
        )

    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "simulated.sam").write_text("\n".join(lines) + "\n")
    header = f">{REF_NAME}\n"
    fasta = header + "".join(ref[i : i + LINE] + "\n" for i in range(0, REF_LEN, LINE))
    (outdir / "simulated.fa").write_text(fasta)
    (outdir / "simulated.fa.fai").write_text(
        f"{REF_NAME}\t{REF_LEN}\t{len(header)}\t{LINE}\t{LINE + 1}\n"
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
