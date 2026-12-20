#!/usr/bin/env python3
"""Writes the inputs of the golden cases pmdtools/edges-*: small SAM files on
the reference pmdtools_edges.fa, each with the reads that show one thing about
how PMDtools 0.60 counts the tables of --deamination and --platypus.

Inputs only. What PMDtools makes of them is never decided here; that comes from
running it in the pinned container through `cargo xtask golden`.

Every read has an MD tag and an NM tag computed from the reference, and
qualities, unless it is the point of the read to lack them. Damage is planted
as C>T near the 5' end and G>A near the 3' end of the molecule.

Usage, from tests/fixtures: python3 make_pmdtools_edges.py
"""
import random

SEED = 20261220
NAME = "chrE"


def make_reference(rng):
    # Random bases, then CpG sites where the reads below need them.
    bases = [rng.choice("ACGT") for _ in range(600)]
    return bases


COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N", "K": "M", "M": "K"}


def md_and_nm(reference, position, cigar, read):
    """The MD and NM tags of an alignment of `read` at 0-based `position`."""
    md, matches, nm = "", 0, 0
    r, q = position, 0
    for length, op in cigar:
        if op in "M=X":
            for _ in range(length):
                if read[q] == reference[r]:
                    matches += 1
                else:
                    md += f"{matches}{reference[r]}"
                    matches = 0
                    nm += 1
                r += 1
                q += 1
        elif op in "IS":
            if op == "I":
                nm += length
            q += length
        elif op == "D":
            md += f"{matches}^{''.join(reference[r:r + length])}"
            matches = 0
            nm += length
            r += length
        elif op == "N":
            r += length
        elif op == "H":
            pass
    return md + str(matches), nm


def parse_cigar(text):
    out, number = [], ""
    for ch in text:
        if ch.isdigit():
            number += ch
        else:
            out.append((int(number), ch))
            number = ""
    return out


def aligned_read(reference, position, cigar, rng, insert="T", clip="G"):
    """Read bases for a CIGAR: the reference where aligned, `insert` and `clip`
    bases where the read has bases of its own."""
    read = []
    r = position
    for length, op in cigar:
        if op in "M=X":
            read.extend(reference[r:r + length])
            r += length
        elif op == "I":
            read.extend(insert * length)
        elif op == "S":
            read.extend(clip * length)
        elif op in "DN":
            r += length
    return read


def damage(read, cigar, reverse, rng, rate=0.9):
    """C>T on the first bases of the molecule and G>A on the last, read
    positions counted from the ends of the read."""
    out = list(read)
    n = len(out)
    for i in range(min(3, n)):
        # 5' end of the molecule: the first read bases of a forward read, the
        # last of a reverse read, where the molecule's C is the read's G.
        j = n - 1 - i if reverse else i
        if not reverse and out[j] == "C" and rng.random() < rate:
            out[j] = "T"
        if reverse and out[j] == "G" and rng.random() < rate:
            out[j] = "A"
        k = i if reverse else n - 1 - i
        if not reverse and out[k] == "G" and rng.random() < rate:
            out[k] = "A"
        if reverse and out[k] == "C" and rng.random() < rate:
            out[k] = "T"
    return out


def sam_line(name, flag, position, cigar_text, read, reference, quals=True, md=True):
    cigar = parse_cigar(cigar_text)
    tags = []
    if md:
        md_tag, nm = md_and_nm(reference, position, cigar, read)
        tags = [f"NM:i:{nm}", f"MD:Z:{md_tag}"]
    qual = "I" * len(read) if quals else "*"
    return "\t".join(
        [name, str(flag), NAME, str(position + 1), "37", cigar_text, "*", "0", "0", "".join(read), qual]
        + tags
    )


def write(name, header, lines):
    with open(name, "w") as out:
        out.write(header)
        for line in lines:
            out.write(line + "\n")


def main():
    rng = random.Random(SEED)
    reference = make_reference(rng)
    # Places that the reads below rely on, all on the forward strand:
    # a C right before a deletion whose first deleted base is G, so the C is
    # in CpG context, and the base after the deletion is not G.
    reference[100:106] = list("ACGTAA")  # read 'before_deletion' deletes 102..103 ("GT")
    reference[99] = "T"
    # a C right before an insertion, followed by G in the reference.
    reference[200:204] = list("TCGA")
    # a G right after a deletion whose last deleted base is C.
    reference[300:306] = list("ATCGAT")
    sequence = "".join(reference)
    with open("pmdtools_edges.fa", "w") as out:
        out.write(f">{NAME}\n")
        for i in range(0, len(sequence), 60):
            out.write(sequence[i:i + 60] + "\n")
    header = f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{NAME}\tLN:{len(sequence)}\n"

    def read(name, flag, position, cigar, **kw):
        bases = aligned_read(reference, position, parse_cigar(cigar), rng)
        bases = damage(bases, parse_cigar(cigar), flag & 16, rng)
        return sam_line(name, flag, position, cigar, bases, reference, **kw)

    # Reads that PMDtools counts as this tool does: plain matches, deletions
    # without insertions or clips, both strands.
    plain = []
    for i in range(40):
        position = rng.randint(0, 500)
        flag = 16 if i % 2 else 0
        cigar = rng.choice(["40M", "35M", "20M2D18M", "15M1D25M"])
        plain.append(read(f"plain{i:02d}", flag, position, cigar))
    write("pmdtools_edges_plain.sam", header, plain)

    # A deletion together with a soft clip or an insertion: PMDtools rebuilds
    # the reference of such a read from a string that holds the deleted bases.
    write(
        "pmdtools_edges_deletion_and_clip.sam",
        header,
        [
            read("clip_then_deletion", 0, 400, "3S20M3D20M"),
            read("insertion_then_deletion", 0, 450, "15M2I15M2D10M"),
            read("reverse_clip_deletion", 16, 420, "20M2D20M4S"),
        ],
    )

    # The CpG context next to an indel: a C before a deletion that starts with
    # G, a C before an insertion that the reference follows with G, a G after
    # a deletion that ends with C.
    write(
        "pmdtools_edges_indel_context.sam",
        header,
        [
            read("c_before_deletion", 0, 100, "2M2D30M"),
            read("c_before_insertion", 0, 200, "2M1I30M"),
            read("g_after_deletion", 16, 270, "31M2D11M"),
        ],
    )

    # Reads that PMDtools leaves out: hard clips, a skipped region, padding,
    # no qualities, no MD tag. And reads it counts whatever their flags say.
    left_out = [
        read("hard_clipped", 0, 10, "3H30M"),
        read("skipped", 0, 60, "15M20N15M"),
        read("padded", 0, 130, "15M1P15M"),
        read("no_qualities", 0, 160, "30M", quals=False),
    ]
    no_md = aligned_read(reference, 190, parse_cigar("30M"), rng)
    no_md = damage(no_md, parse_cigar("30M"), False, rng)
    write(
        "pmdtools_edges_left_out.sam",
        header,
        left_out + [sam_line("no_md", 0, 190, "30M", no_md, reference, md=False)],
    )
    # The same with an MD tag on the read without one: what PMDtools counts
    # when it is given the read that this tool counts with a reference.
    write(
        "pmdtools_edges_left_out_with_md.sam",
        header,
        left_out + [sam_line("no_md", 0, 190, "30M", no_md, reference)],
    )
    flagged = [
        read("duplicate", 1024, 220, "30M"),
        read("secondary", 256, 250, "30M"),
        read("qc_fail", 512, 280, "30M"),
        read("plain", 0, 310, "30M"),
    ]
    write("pmdtools_edges_flags.sam", header, flagged)
    # The one read that the default filters of this tool keep.
    write("pmdtools_edges_flags_kept.sam", header, flagged[3:])

    # A reverse read with a base other than A, C, G, T, N, Y and R, which
    # PMDtools' reverse complement drops.
    bases = aligned_read(reference, 350, parse_cigar("30M"), rng)
    bases[10] = "K"
    forward = read("forward", 0, 350, "30M")
    write(
        "pmdtools_edges_iupac.sam",
        header,
        [sam_line("reverse_k", 16, 350, "30M", bases, reference), forward],
    )
    # The same with N in place of K, which PMDtools keeps in its place.
    bases[10] = "N"
    write(
        "pmdtools_edges_iupac_n.sam",
        header,
        [sam_line("reverse_k", 16, 350, "30M", bases, reference), forward],
    )


if __name__ == "__main__":
    main()
