#!/usr/bin/env python3
"""Writes the `basic` fixture: a small reference and reads with damage-like substitutions.

Inputs only. Expected outputs are never produced here; they come from running the
original tools through `cargo xtask golden`.

The reads are single-end, fully matched (CIGAR is one M operation), on both strands,
with C>T at the 5' end and G>A at the 3' end of the molecule plus a few other
mismatches. MD and NM are computed from the reference, so they are correct by
construction. The random generator is seeded; rerunning the script rewrites
identical files.

Usage: python3 make_basic.py <output directory>
"""
import random
import sys
from pathlib import Path

REF_NAME = "ref1"
REF_LEN = 400
N_READS = 60
SEED = 20261218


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


def main(outdir: Path) -> None:
    rng = random.Random(SEED)
    ref = "".join(rng.choice("ACGT") for _ in range(REF_LEN))

    lines = ["@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{REF_NAME}\tLN:{REF_LEN}"]
    reads = []
    for i in range(N_READS):
        length = rng.randint(30, 70)
        pos = rng.randint(0, REF_LEN - length)
        reverse = rng.random() < 0.45
        ref_slice = ref[pos : pos + length]
        seq = list(ref_slice)
        # Damage in molecule orientation. SAM stores the forward reference strand, so on a
        # reverse read the molecule's 5' end is the right end and C>T appears as G>A there.
        for k in range(length):
            from_5p = (length - 1 - k) if reverse else k
            from_3p = k if reverse else (length - 1 - k)
            ct, ga = ("G", "A"), ("C", "T")
            if not reverse:
                ct, ga = ("C", "T"), ("G", "A")
            if seq[k] == ct[0] and rng.random() < 0.5 * 0.6**from_5p:
                seq[k] = ct[1]
            elif seq[k] == ga[0] and rng.random() < 0.5 * 0.6**from_3p:
                seq[k] = ga[1]
            elif rng.random() < 0.01:
                seq[k] = rng.choice([b for b in "ACGT" if b != seq[k]])
        seq = "".join(seq)
        nm = sum(a != b for a, b in zip(ref_slice, seq))
        reads.append((pos, i, 16 if reverse else 0, length, seq, md_tag(ref_slice, seq), nm))

    for pos, i, flag, length, seq, md, nm in sorted(reads):
        lines.append(
            f"read{i:03d}\t{flag}\t{REF_NAME}\t{pos + 1}\t37\t{length}M\t*\t0\t0\t"
            f"{seq}\t{'I' * length}\tNM:i:{nm}\tMD:Z:{md}"
        )

    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "basic.sam").write_text("\n".join(lines) + "\n")
    fasta = [f">{REF_NAME}"] + [ref[i : i + 60] for i in range(0, REF_LEN, 60)]
    (outdir / "ref1.fa").write_text("\n".join(fasta) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
