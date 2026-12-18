#!/usr/bin/env python3
"""Writes the fixtures for MD tags and reference lookup.

Inputs only. Expected outputs are never produced here; they come from running the
original tools through `cargo xtask golden`.

Unlike make_edge.py, the MD tags here are written by hand, because several of them
are meant to be unusual or wrong. Every read has its own length, so a read can be
found again in a length distribution.

Files:

  masked.fa            chrM1 (200 bases) with a soft-masked stretch, one IUPAC code and
                       a run of N; chrM2 (60 bases) for reads that run off the end.
  md_shapes.sam        Reads with MD tags that are valid or tolerated, and every CIGAR
                       operation. To be used without a reference.
  md_malformed.sam     Reads whose MD tag contradicts the CIGAR, between good reads.
  md_run_over_deletion_clipped.sam
                       One more such read, which the Java tool handles differently.
  no_md_masked.sam     Reads without MD on the special positions of masked.fa.

Usage: python3 make_reference.py <output directory>
"""
import random
import sys
from pathlib import Path

SEED = 20261220
LOWER = (40, 80)  # soft-masked stretch of chrM1
IUPAC = 100  # position of the R in chrM1
NS = (120, 124)  # run of N in chrM1


def other(base: str) -> str:
    return {"A": "C", "C": "A", "G": "T", "T": "G"}[base.upper()]


def put(seq: str, offset: int, text: str) -> str:
    return seq[:offset] + text + seq[offset + len(text) :]


def fai(fasta: Path) -> None:
    """Writes the .fai index next to a FASTA file whose sequence lines are 60 bases wide."""
    out, offset, name, length, start = [], 0, None, 0, 0
    for line in fasta.read_text().splitlines(keepends=True):
        if line.startswith(">"):
            if name is not None:
                out.append(f"{name}\t{length}\t{start}\t60\t61")
            name, length, start = line[1:].split()[0], 0, offset + len(line)
        else:
            length += len(line.strip())
        offset += len(line)
    out.append(f"{name}\t{length}\t{start}\t60\t61")
    Path(str(fasta) + ".fai").write_text("\n".join(out) + "\n")


def write_sam(path: Path, refs, reads) -> None:
    """`reads` is a list of (name, flag, refname, 0-based position, cigar, seq, md or None)."""
    lines = ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{n}\tLN:{len(s)}" for n, s in refs.items()]
    lengths = [len(seq) for *_, seq, _ in reads]
    assert len(set(lengths)) == len(lengths), f"{path.name}: read lengths must be distinct: {sorted(lengths)}"
    for name, flag, refname, pos, cigar, seq, md in reads:
        tags = "" if md is None else f"\tMD:Z:{md}"
        lines.append(f"{name}\t{flag}\t{refname}\t{pos + 1}\t37\t{cigar}\t*\t0\t0\t{seq}\t{'I' * len(seq)}{tags}")
    path.write_text("\n".join(lines) + "\n")


def main(outdir: Path) -> None:
    rng = random.Random(SEED)
    plain1 = "".join(rng.choice("ACGT") for _ in range(200))
    plain2 = "".join(rng.choice("ACGT") for _ in range(60))
    # The read base that will face the R must be able to match (A) or not (C), so fix the plain base.
    plain1 = put(plain1, IUPAC, "A")
    masked1 = put(plain1, LOWER[0], plain1[LOWER[0] : LOWER[1]].lower())
    masked1 = put(masked1, IUPAC, "R")
    masked1 = put(masked1, NS[0], "N" * (NS[1] - NS[0]))
    refs = {"chrM1": masked1, "chrM2": plain2}
    (outdir / "masked.fa").write_text(
        "".join(f">{n}\n" + "\n".join(s[i : i + 60] for i in range(0, len(s), 60)) + "\n" for n, s in refs.items())
    )
    fai(outdir / "masked.fa")

    p = plain1

    def cut(pos: int, n: int) -> str:
        return p[pos : pos + n]

    def mismatch(pos: int, n: int, offset: int) -> str:
        """A read of n bases from pos that differs from the reference at one offset."""
        return put(cut(pos, n), offset, other(p[pos + offset]))

    # --- md_shapes.sam: MD tags that the Java tool accepts, and every CIGAR operation -------
    shapes = [
        ("plain", 0, "chrM1", 0, "30M", cut(0, 30), "30"),
        # The reference base of a mismatch written in lowercase.
        ("md_lowercase_fwd", 0, "chrM1", 5, "31M", mismatch(5, 31, 10), f"10{p[15].lower()}20"),
        ("md_lowercase_rev", 16, "chrM1", 10, "32M", mismatch(10, 32, 10), f"10{p[20].lower()}21"),
        # N as the reference base of a mismatch.
        ("md_n_reference", 0, "chrM1", 15, "33M", cut(15, 33), "10N22"),
        # N in the read, called a match and called a mismatch.
        ("read_n_match", 0, "chrM1", 20, "34M", put(cut(20, 34), 10, "N"), "34"),
        ("read_n_mismatch", 0, "chrM1", 25, "35M", put(cut(25, 35), 10, "N"), f"10{p[35]}24"),
        # MD describes more reference than the alignment covers.
        ("md_longer_number", 0, "chrM1", 30, "36M", cut(30, 36), "46"),
        ("md_longer_tail", 0, "chrM1", 35, "37M", cut(35, 37), "37A5"),
        # A run of matches that continues across an insertion and across a skipped region.
        ("insertion_spanned_fwd", 0, "chrM1", 40, "10M2I26M", cut(40, 10) + "GG" + cut(50, 26), "36"),
        ("skip", 0, "chrM1", 45, "10M50N29M", cut(45, 10) + cut(105, 29), "39"),
        ("hard_clip", 0, "chrM1", 50, "5H40M3H", cut(50, 40), "40"),
        ("eq_and_x", 0, "chrM1", 55, "10=1X30=", mismatch(55, 41, 10), f"10{p[65]}30"),
        ("pad", 0, "chrM1", 60, "10M2P32M", cut(60, 42), "42"),
        # Read bases in lowercase, one of them a mismatch.
        ("read_lowercase", 0, "chrM1", 65, "43M", mismatch(65, 43, 10).lower(), f"10{p[75]}32"),
        # Deleted bases written in lowercase.
        ("deletion_lowercase", 0, "chrM1", 70, "10M2D34M", cut(70, 10) + cut(82, 34), f"10^{p[80:82].lower()}34"),
        ("insertion_spanned_rev", 16, "chrM1", 75, "10M2I33M", cut(75, 10) + "GG" + cut(85, 33), "43"),
        ("clips_rev", 16, "chrM1", 80, "4H3S40M3S2H", "TTT" + cut(80, 40) + "CCC", "40"),
        # Mismatches at the first two bases, written with zero-length runs.
        ("md_leading_zero", 0, "chrM1", 85, "47M",
         put(cut(85, 47), 0, other(p[85]) + other(p[86])), f"0{p[85]}0{p[86]}45"),
        # The MD tag is believed even where the read agrees with the real reference.
        ("md_trusted", 0, "chrM1", 90, "48M", cut(90, 48), f"5{other(p[95])}42"),
        ("skip_rev", 16, "chrM1", 95, "10M40N39M", cut(95, 10) + cut(145, 39), "49"),
        # A dot in place of a base.
        ("read_dot", 0, "chrM1", 100, "50M", put(cut(100, 50), 10, "."), "50"),
    ]
    write_sam(outdir / "md_shapes.sam", refs, shapes)

    # --- md_malformed.sam: MD tags that contradict the CIGAR --------------------------------
    # All reads lie in the plain stretch from 130 on, so the reference can repair them.
    malformed = [
        ("good_fwd", 0, "chrM1", 130, "30M", cut(130, 30), "30"),
        ("md_too_short", 0, "chrM1", 132, "31M", mismatch(132, 31, 5), "20"),
        ("md_iupac", 0, "chrM1", 134, "32M", cut(134, 32), "10R21"),
        ("md_number_over_deletion", 0, "chrM1", 136, "10M2D23M", cut(136, 10) + cut(148, 23), "35"),
        ("md_deletion_in_match", 0, "chrM1", 138, "34M", cut(138, 34), "10^AC22"),
        ("md_deletion_too_long", 0, "chrM1", 140, "10M1D25M", cut(140, 10) + cut(151, 25), f"10^{p[150]}{p[151]}24"),
        ("good_rev", 16, "chrM1", 142, "36M", mismatch(142, 36, 3), f"3{p[145]}32"),
        ("md_too_short_rev", 16, "chrM1", 144, "37M", mismatch(144, 37, 7), "30"),
    ]
    write_sam(outdir / "md_malformed.sam", refs, malformed)

    # --- md_run_over_deletion_clipped.sam ---------------------------------------------------
    # One arrangement of its own: the MD tag has a run of matches where the CIGAR has a
    # deletion, and the read ends in a soft clip. htsjdk then builds a pseudo-reference
    # that is longer than the read without noticing.
    write_sam(outdir / "md_run_over_deletion_clipped.sam", refs, [
        ("good", 0, "chrM1", 130, "30M", cut(130, 30), "30"),
        ("md_run_over_deletion_clipped", 0, "chrM1", 136, "10M2D10M2S", cut(136, 10) + cut(148, 10) + "TT", "22"),
    ])

    # --- no_md_masked.sam: no MD tags, reference bases that are not plain A, C, G, T ---------
    r_at = IUPAC - 85  # offset of the R in a read starting at 85
    n_at = NS[0] - 105  # offset of the N run in a read starting at 105
    no_md = [
        ("plain_fwd", 0, "chrM1", 0, "30M", cut(0, 30), None),
        ("plain_rev", 16, "chrM1", 5, "28M", mismatch(5, 28, 4), None),
        ("masked_match", 0, "chrM1", 45, "31M", cut(45, 31), None),
        ("masked_mismatch_fwd", 0, "chrM1", 42, "32M", mismatch(42, 32, 10), None),
        ("masked_mismatch_rev", 16, "chrM1", 44, "33M", mismatch(44, 33, 10), None),
        ("masked_read_lowercase", 0, "chrM1", 41, "29M", mismatch(41, 29, 10).lower(), None),
        # The reference has R (A or G) at one position: the read has A, C, or R itself.
        ("iupac_read_a", 0, "chrM1", 85, "34M", put(cut(85, 34), r_at, "A"), None),
        ("iupac_read_c", 0, "chrM1", 85, "27M", put(cut(85, 27), r_at, "C"), None),
        ("iupac_read_r", 0, "chrM1", 85, "35M", put(cut(85, 35), r_at, "R"), None),
        # The reference has NNNN: the read has bases, or N as well.
        ("n_reference_read_bases", 0, "chrM1", 105, "36M", put(cut(105, 36), n_at, "ACGT"), None),
        ("n_reference_read_n", 0, "chrM1", 105, "37M", put(cut(105, 37), n_at, "NNNN"), None),
        ("deletion_masked", 0, "chrM1", 50, "10M2D28M", cut(50, 10) + cut(62, 28), None),
        ("deletion_iupac", 0, "chrM1", 89, "10M2D29M", cut(89, 10) + cut(101, 29), None),
        ("clip_and_insertion", 0, "chrM1", 130, "5S10M2I24M",
         "TTTTT" + put(cut(130, 10), 3, other(p[133])) + "GG" + cut(140, 24), None),
        # Runs 10 bases past the end of chrM2.
        ("past_the_end", 0, "chrM2", 40, "40M", plain2[40:] + "ACGTACGTAC" + "ACGTACGTAC", None),
    ]
    write_sam(outdir / "no_md_masked.sam", refs, no_md)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
