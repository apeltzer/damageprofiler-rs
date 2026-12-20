#!/usr/bin/env python3
"""Writes the `library` fixture: reads on a reference rich in CpG, with damage
that depends on the CpG context and on both ends of the molecule.

Inputs only. Expected outputs are never produced here; they come from running the
original tools through `cargo xtask golden`.

The reference, `library.fa` with its index, is one sequence `chrL` of 4,000 bases, drawn
so that more than half of its Cs are followed by a G. The reads are single-end, fully matched
(CIGAR is one M operation), on both strands, 40 to 80 bases long, with MD and NM computed
from the reference. Their damage is drawn on the molecule, the reverse complement of the
stored sequence for a reverse-strand read:

- C>T in CpG context at every position, more often near either end;
- C>T outside CpG context at the first and at the last base only, as a library treated
  with UDG-half keeps it;
- G>A in the last five bases of the 3' end, in either context.

It is not the pattern of one kind of library: it gives every library type and treatment
of `profile` numbers to count at both ends. There are no other substitutions.

A G is changed only within five bases of the 3' end and every read has at least 40 bases,
so in the first 30 bases from the 5' end the read has a G after a C exactly where the
reference has one. PMDtools 0.60 `--deamination --CpG` takes the context of a C from the
read where it means the reference, and on this fixture the two agree.

`library_slips.sam` has two reads on the same reference that show where PMDtools takes
the context of a base from elsewhere than the reference, each alone at the row of its
table where it shows:

- `slip_read`, forward, 40 bases: its one C in CpG context among its first 30 bases is
  at index 3, and the G after it is read as A. With `--CpG` the context of the C is that
  of the read, so the C is not counted at row 3.
- `slip_wrap`, forward, 20 bases: it begins with a G after a reference base other than C,
  and its last base is a C before a G of the reference. With `--CpG` and `--UDGhalf` the
  base before the first G is taken from the end of the read (Python's index -1), so the G
  is counted at row 19 from the 3' end, and the last C is never counted.

Usage: python3 make_library.py <output directory>
"""
import random
import sys
from pathlib import Path

REF_NAME = "chrL"
REF_LEN = 4000
LINE = 60
N_READS = 1000
SEED = 20261221
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def reverse_complement(bases: str) -> str:
    return "".join(COMPLEMENT[base] for base in reversed(bases))


def reference(rng: random.Random) -> str:
    bases = [rng.choice("ACGT")]
    while len(bases) < REF_LEN:
        if bases[-1] == "C" and rng.random() < 0.4:
            bases.append("G")
        else:
            bases.append(rng.choice("ACGT"))
    return "".join(bases)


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


def damaged(rng: random.Random, molecule_ref: str, before: str, after: str) -> str:
    """The molecule with its damage. `before` and `after` are the reference bases next to
    it on its strand, empty at the ends of the sequence, for the context at its edges."""
    length = len(molecule_ref)
    seq = list(molecule_ref)
    for k, base in enumerate(molecule_ref):
        d5, d3 = k, length - 1 - k
        following = molecule_ref[k + 1] if k + 1 < length else after
        preceding = molecule_ref[k - 1] if k > 0 else before
        if base == "C":
            if following == "G":
                p = 0.05 + 0.4 * 0.75**d5 + 0.3 * 0.75**d3
            elif d5 == 0:
                p = 0.3
            elif d3 == 0:
                p = 0.25
            else:
                p = 0.0
            if rng.random() < p:
                seq[k] = "T"
        elif base == "G" and d3 < 5:
            p = (0.5 if preceding == "C" else 0.3) * 0.6**d3
            if rng.random() < p:
                seq[k] = "A"
    return "".join(seq)


def slips(ref: str) -> list:
    """The two reads of `library_slips.sam`, as (position, name, sequence, reference)."""

    def cpg_c(bases: str, i: int) -> bool:
        return bases[i] == "C" and bases[i + 1] == "G"

    first = next(
        p
        for p in range(1, REF_LEN - 41)
        if [i for i in range(30) if cpg_c(ref[p : p + 41], i)] == [3]
    )
    slip_read = list(ref[first : first + 40])
    slip_read[4] = "A"
    second = next(
        q
        for q in range(1, REF_LEN - 21)
        if ref[q] == "G"
        and ref[q - 1] != "C"
        and ref[q + 19] == "C"
        and ref[q + 20] == "G"
        and not cpg_c(ref, q + 3)
    )
    return sorted(
        [
            (first, "slip_read", "".join(slip_read), ref[first : first + 40]),
            (second, "slip_wrap", ref[second : second + 20], ref[second : second + 20]),
        ]
    )


def main(outdir: Path) -> None:
    rng = random.Random(SEED)
    ref = reference(rng)

    reads = []
    for i in range(N_READS):
        length = rng.randint(40, 80)
        pos = rng.randint(0, REF_LEN - length)
        reverse = rng.random() < 0.5
        ref_slice = ref[pos : pos + length]
        left = ref[pos - 1] if pos > 0 else ""
        right = ref[pos + length] if pos + length < REF_LEN else ""
        if reverse:
            molecule_ref = reverse_complement(ref_slice)
            before, after = (COMPLEMENT.get(right, ""), COMPLEMENT.get(left, ""))
        else:
            molecule_ref, before, after = ref_slice, left, right
        molecule = damaged(rng, molecule_ref, before, after)
        seq = reverse_complement(molecule) if reverse else molecule
        nm = sum(a != b for a, b in zip(ref_slice, seq))
        reads.append((pos, i, 16 if reverse else 0, length, seq, md_tag(ref_slice, seq), nm))

    lines = ["@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:{REF_NAME}\tLN:{REF_LEN}"]
    for pos, i, flag, length, seq, md, nm in sorted(reads):
        lines.append(
            f"read{i:04d}\t{flag}\t{REF_NAME}\t{pos + 1}\t37\t{length}M\t*\t0\t0\t"
            f"{seq}\t{'I' * length}\tNM:i:{nm}\tMD:Z:{md}"
        )

    slip_lines = lines[:2]
    for pos, name, seq, ref_slice in slips(ref):
        nm = sum(a != b for a, b in zip(ref_slice, seq))
        slip_lines.append(
            f"{name}\t0\t{REF_NAME}\t{pos + 1}\t37\t{len(seq)}M\t*\t0\t0\t"
            f"{seq}\t{'I' * len(seq)}\tNM:i:{nm}\tMD:Z:{md_tag(ref_slice, seq)}"
        )

    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "library.sam").write_text("\n".join(lines) + "\n")
    (outdir / "library_slips.sam").write_text("\n".join(slip_lines) + "\n")
    header = f">{REF_NAME}\n"
    fasta = header + "".join(ref[i : i + LINE] + "\n" for i in range(0, REF_LEN, LINE))
    (outdir / "library.fa").write_text(fasta)
    (outdir / "library.fa.fai").write_text(
        f"{REF_NAME}\t{REF_LEN}\t{len(header)}\t{LINE}\t{LINE + 1}\n"
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
