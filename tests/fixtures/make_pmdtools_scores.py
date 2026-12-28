#!/usr/bin/env python3
"""Writes pmdtools_scores.sam: reads that show how PMDtools 0.60 scores.

Reads of other fixtures, each a few with one property, and reads of its own
at the end. One file, so that a mode of PMDtools is one golden case.
"""

import pathlib

here = pathlib.Path(__file__).parent
SOURCES = [
    ("pmdtools_edges_plain.sam", None),
    ("pmdtools_edges_deletion_and_clip.sam", None),
    ("pmdtools_edges_indel_context.sam", None),
    ("pmdtools_edges_iupac.sam", None),
    ("pmdtools_edges_iupac_n.sam", None),
    ("pmdtools_edges_flags.sam", None),
    ("pmdtools_edges_left_out_with_md.sam", None),
    ("library_slips.sam", None),
    ("library.sam", 40),
]

header, sequences, reads = ["@HD\tVN:1.6\tSO:unsorted"], {}, []
for number, (name, most) in enumerate(SOURCES):
    lines = (here / name).read_text().splitlines()
    for line in lines:
        if line.startswith("@SQ"):
            sequences[line.split("\t")[1]] = line
    for line in [line for line in lines if not line.startswith("@")][:most]:
        reads.append(f"{number}_{line}")

SEQ = "CACGTTAGCCGATAGGCATTCGAACGTTGC"


def read(name, cigar="30M", md="30", seq=SEQ, flag=0, qual=None, tags=""):
    qual = "I" * len(seq) if qual is None else qual
    place = next(iter(sequences)).removeprefix("SN:")
    fields = [name, flag, place, 101, 37, cigar, "*", 0, 0, seq, qual]
    if md is not None:
        fields.append(f"MD:Z:{md}")
    line = "\t".join(map(str, fields))
    reads.append(line + tags)


T_FIRST = "T" + SEQ[1:]
# Text that names UDG, anywhere in the line, limits the Cs that count.
read("no_text", md="0C29", seq=T_FIRST)
read("sample_text", md="0C29", seq=T_FIRST, tags="\tRG:Z:sample_UDG")
read("sample_text_reverse", md="0C29", seq=T_FIRST, flag=16, tags="\tRG:Z:sample_UDG")
read("no_treatment_text", md="0C29", seq=T_FIRST, tags="\tRG:Z:sample_noUDG")
read("name_UDG", md="0C29", seq=T_FIRST)
# Second to last and last base: C read as T.
read("ends_text", md="28C0C0", seq=SEQ[:28] + "TT", tags="\tRG:Z:UDG")
read("ends_no_text", md="28C0C0", seq=SEQ[:28] + "TT")
# G at the first base, and a C as the last: a neighbour around the end.
read("around", md="30", seq="G" + SEQ[1:])
# = and X in the CIGAR string, alone and with a clip.
read("equal", cigar="10=1X19=", md="10C19", seq=SEQ[:10] + "T" + SEQ[11:])
read("equal_clip", cigar="5S5=1X19=", md="5C19", seq=SEQ[:10] + "T" + SEQ[11:])
# MD tags without a 0 after a deletion or between substitutions, and in lowercase.
read("no_zero_deletion", cigar="10M2D20M", md="10^ACT19")
read("no_zero_between", md="10AC18")
read("lowercase", md="10c19", seq=SEQ[:10] + "T" + SEQ[11:])
# The tag of an earlier run, also not at the end.
read("scored_before", md="0C29", seq=T_FIRST, tags="\tDS:Z:99.5\tXX:Z:after")
# Qualities from the lowest to the highest.
read("low_quality", md="0C29", seq=T_FIRST, qual="".join(chr(33 + q * 3) for q in range(30)))
read("tagless", md=None)
read("one_base", cigar="1M", md="1", seq="C")
read("two_bases", cigar="2M", md="2", seq="CG")
read("no_bases_that_tell", cigar="8M", md="8", seq="ATTATAAT")
read("no_qualities", qual="*")

text = "\n".join(header + list(sequences.values()) + reads) + "\n"
(here / "pmdtools_scores.sam").write_text(text)
