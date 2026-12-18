#!/usr/bin/env python3
"""Writes the edge-case fixtures: one small SAM file per behaviour under test.

Inputs only. Expected outputs are never produced here; they come from running the
original tools through `cargo xtask golden`.

Every read is described in forward-strand coordinates as a start position and a list
of operations, and the script derives SEQ, CIGAR, MD and NM from the reference, so
the tags are correct by construction. Reads match the reference unless an operation
says otherwise, which keeps each file's signal isolated.

Operations: ("M", n) aligned bases; ("X", base) one aligned mismatching base;
("I", seq) insertion; ("D", n) deletion; ("S", seq) soft clip.

Usage: python3 make_edge.py <output directory>   (needs ref1.fa from make_basic.py)
"""
import random
import sys
from pathlib import Path

SEED = 20261219
REF2_NAME = "gi|15826865|ref|NC_002677.1|"


def read_fasta(path: Path) -> str:
    return "".join(line.strip() for line in path.read_text().splitlines() if not line.startswith(">"))


def build(ref: str, pos: int, ops):
    """Returns (seq, cigar, md, nm) for a read starting at 0-based `pos`."""
    seq, cigar, md, run, nm, r = [], [], [], 0, 0, pos

    def push(op, n):
        if cigar and cigar[-1][0] == op:
            cigar[-1][1] += n
        else:
            cigar.append([op, n])

    for op, arg in ops:
        if op == "M":
            seq.append(ref[r : r + arg])
            run += arg
            r += arg
            push("M", arg)
        elif op == "X":
            assert arg != ref[r], "X must differ from the reference"
            seq.append(arg)
            md.append(f"{run}{ref[r]}")
            run, nm, r = 0, nm + 1, r + 1
            push("M", 1)
        elif op == "I":
            seq.append(arg)
            nm += len(arg)
            push("I", len(arg))
        elif op == "D":
            md.append(f"{run}^{ref[r : r + arg]}")
            run, nm, r = 0, nm + arg, r + arg
            push("D", arg)
        elif op == "S":
            seq.append(arg)
            push("S", len(arg))
        else:
            raise ValueError(op)
    md.append(str(run))
    return "".join(seq), "".join(f"{n}{o}" for o, n in cigar), "".join(md), nm


def sam(path: Path, refs, reads, with_md=True):
    """`refs` is {name: sequence}; `reads` is a list of (name, flag, refname, pos, ops)."""
    lines = ["@HD\tVN:1.6\tSO:unsorted"] + [f"@SQ\tSN:{n}\tLN:{len(s)}" for n, s in refs.items()]
    for name, flag, refname, pos, ops in reads:
        if flag & 4:
            seq = ops
            lines.append(f"{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{'I' * len(seq)}")
            continue
        seq, cigar, md, nm = build(refs[refname], pos, ops)
        tags = f"\tNM:i:{nm}\tMD:Z:{md}" if with_md else ""
        lines.append(f"{name}\t{flag}\t{refname}\t{pos + 1}\t37\t{cigar}\t*\t0\t0\t{seq}\t{'I' * len(seq)}{tags}")
    path.write_text("\n".join(lines) + "\n")


def fai(fasta: Path) -> None:
    """Writes the .fai index next to a FASTA file whose sequence lines are all 60 bases wide."""
    out, offset, name, length = [], 0, None, 0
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


def other(base: str) -> str:
    return {"A": "C", "C": "A", "G": "T", "T": "G"}[base]


def main(outdir: Path) -> None:
    ref1 = read_fasta(outdir / "ref1.fa")
    rng = random.Random(SEED)
    ref2 = "".join(rng.choice("ACGT") for _ in range(300))
    one = {"ref1": ref1}
    two = {"ref1": ref1, REF2_NAME: ref2}
    (outdir / "two_refs.fa").write_text(
        "".join(f">{n}\n" + "\n".join(s[i : i + 60] for i in range(0, len(s), 60)) + "\n" for n, s in two.items())
    )

    # Soft clips. Two forward and two reverse reads, clipped at the left or right end, no mismatches.
    sam(outdir / "softclip.sam", one, [
        ("clip_left_fwd", 0, "ref1", 50, [("S", "AAAAA"), ("M", 40)]),
        ("clip_right_fwd", 0, "ref1", 100, [("M", 40), ("S", "CCCCC")]),
        ("clip_left_rev", 16, "ref1", 150, [("S", "GGGGG"), ("M", 40)]),
        ("clip_right_rev", 16, "ref1", 200, [("M", 40), ("S", "TTTTT")]),
    ])

    # Insertions of each base and deletions, at read offset 10, on both strands.
    indel_reads = []
    for i, base in enumerate("ACGT"):
        indel_reads.append((f"ins_{base}_fwd", 0, "ref1", 20 + 10 * i, [("M", 10), ("I", base), ("M", 30)]))
        indel_reads.append((f"ins_{base}_rev", 16, "ref1", 120 + 10 * i, [("M", 10), ("I", base), ("M", 30)]))
    indel_reads += [
        ("del_2_fwd", 0, "ref1", 220, [("M", 10), ("D", 2), ("M", 30)]),
        ("del_2_rev", 16, "ref1", 260, [("M", 10), ("D", 2), ("M", 30)]),
        ("del_then_mismatch_fwd", 0, "ref1", 300, [("M", 10), ("D", 1), ("X", other(ref1[311])), ("M", 29)]),
    ]
    sam(outdir / "indels.sam", one, indel_reads)

    # Flags. One plain read, then one read per flag of interest, all perfect matches of length 40.
    sam(outdir / "flags.sam", one, [
        ("plain", 0, "ref1", 10, [("M", 40)]),
        ("secondary", 256, "ref1", 20, [("M", 41)]),
        ("qcfail", 512, "ref1", 30, [("M", 42)]),
        ("duplicate", 1024, "ref1", 40, [("M", 43)]),
        ("supplementary", 2048, "ref1", 50, [("M", 44)]),
        ("unmapped", 4, None, 0, ref1[60:105]),
        ("paired_first", 1 + 2 + 32 + 64, "ref1", 70, [("M", 46)]),
        ("paired_second_rev", 1 + 2 + 16 + 128, "ref1", 150, [("M", 47)]),
    ])

    # Merged-read naming: three reads carry the M_ prefix, two do not.
    sam(outdir / "merged_names.sam", one, [
        ("M_read1", 0, "ref1", 10, [("M", 40)]),
        ("M_read2", 16, "ref1", 60, [("M", 45)]),
        ("M_read3", 0, "ref1", 110, [("M", 50)]),
        ("F_read4", 0, "ref1", 160, [("M", 55)]),
        ("read5", 16, "ref1", 210, [("M", 60)]),
    ])

    # Two references, with mismatches at molecule position 1 so the per-reference tables differ.
    two_ref_reads = []
    for i in range(6):
        p = 10 + 30 * i
        two_ref_reads.append((f"r1_{i}", 0, "ref1", p, [("X", other(ref1[p])), ("M", 39)]))
    for i in range(4):
        p = 15 + 40 * i
        two_ref_reads.append((f"r2_{i}", 16, REF2_NAME, p, [("M", 44), ("X", other(ref2[p + 44]))]))
    sam(outdir / "two_refs.sam", two, two_ref_reads)
    # The same reads with the second reference called ref10: one name is the start of the
    # other, which shows whether a species is matched by the whole name.
    (outdir / "prefix_refs.sam").write_text((outdir / "two_refs.sam").read_text().replace(REF2_NAME, "ref10"))
    (outdir / "species_ref10.txt").write_text("ref10\n")
    # Spaces and a tab around the names, and an empty line between them.
    (outdir / "species_spaces.txt").write_text("  ref10 \t\nref1  \n")
    (outdir / "species_empty_line.txt").write_text("ref10\n\nref1\n")
    # Inputs with no reads to count, with one read, and with reads shorter than the 25
    # positions DamageProfiler writes by default.
    sam(outdir / "header_only.sam", one, [])
    sam(outdir / "only_unmapped.sam", one, [
        ("unmapped_a", 4, None, 0, ref1[10:50]),
        ("unmapped_b", 4, None, 0, ref1[60:95]),
    ])
    c = ref1.index("C", 30)
    sam(outdir / "single_fwd.sam", one, [("only_fwd", 0, "ref1", c, [("X", "T"), ("M", 41)])])
    sam(outdir / "single_rev.sam", one, [("only_rev", 16, "ref1", 90, [("M", 37), ("X", other(ref1[127]))])])
    c = ref1.index("C", 200)
    sam(outdir / "short_reads.sam", one, [
        ("short_12", 0, "ref1", 20, [("M", 12)]),
        ("short_15", 0, "ref1", c, [("X", "T"), ("M", 14)]),
        ("short_20", 0, "ref1", 250, [("M", 20)]),
        ("short_18_rev", 16, "ref1", 300, [("M", 18)]),
    ])
    # Reference names. DamageProfiler mangles names that contain the substring "ref", so
    # behaviour with a FASTA has to be tested on a name without it. chrT is ref1 renamed.
    basic = (outdir / "basic.sam").read_text().replace("SN:ref1", "SN:chrT").replace("\tref1\t", "\tchrT\t")
    (outdir / "basic_chrT.sam").write_text(basic)
    (outdir / "basic_chrT_no_md.sam").write_text(
        "\n".join(line.split("\tNM:i:")[0] for line in basic.splitlines()) + "\n"
    )
    (outdir / "chrT.fa").write_text((outdir / "ref1.fa").read_text().replace(">ref1", ">chrT"))
    # The same reads under a header that gives chrT 500 bases, where chrT.fa has 400: what a
    # file looks like that was aligned to another version of the reference.
    for name in ["basic_chrT", "basic_chrT_no_md"]:
        text = (outdir / f"{name}.sam").read_text()
        (outdir / f"{name}_header_500.sam").write_text(text.replace("SN:chrT\tLN:400", "SN:chrT\tLN:500"))
    fai(outdir / "chrT.fa")
    # One reference whose name has the NCBI form gi|...|ref|...|, with and without MD tags.
    gi = {REF2_NAME: ref2}
    gi_reads = [r for r in two_ref_reads if r[2] == REF2_NAME]
    sam(outdir / "gi.sam", gi, gi_reads)
    sam(outdir / "gi_no_md.sam", gi, gi_reads, with_md=False)
    (outdir / "gi.fa").write_text(f">{REF2_NAME}\n" + "\n".join(ref2[i : i + 60] for i in range(0, 300, 60)) + "\n")
    fai(outdir / "gi.fa")
    fai(outdir / "ref1.fa")
    (outdir / "species.txt").write_text(f"ref1\n{REF2_NAME}\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
