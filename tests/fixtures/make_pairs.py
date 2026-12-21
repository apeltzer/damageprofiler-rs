#!/usr/bin/env python3
"""Writes `library_pairs.sam`: each read of `library.sam` as a pair that was not merged.

Inputs only. Expected outputs are never produced here.

Each read of `library.sam` is a whole molecule, 40 to 80 bases, fully matched. Here it is
cut into the two reads that sequencing it from both ends would give, of 35 bases each:

- the first read is the first 35 bases of the molecule, on the strand of the read;
- the last read is the last 35 bases of the molecule, on the other strand;
- both are a proper pair (flags 0x1, 0x2 and 0x40 or 0x80, with the strand of the mate),
  with the template length of the molecule, positive for the leftmost read, and `MD`
  and `NM` computed from `library.fa`.

A molecule shorter than 70 bases gives two reads that overlap. Counted as the two ends of
their fragments, the pairs give at each of the first 35 positions from either end what
the molecules give, and the template lengths are the lengths of the molecules.

Usage: python3 make_pairs.py   (from tests/fixtures)
"""

from pathlib import Path

MATE = 35
HERE = Path(__file__).resolve().parent


def reference():
    lines = (HERE / "library.fa").read_text().splitlines()
    return "".join(line.strip() for line in lines[1:]).upper()


def md_and_nm(read, ref):
    """MD and NM of an alignment of `read` to `ref` without insertions or deletions."""
    md, run, nm = [], 0, 0
    for base, expected in zip(read, ref):
        if base == expected:
            run += 1
        else:
            md.append(f"{run}{expected}")
            run = 0
            nm += 1
    md.append(str(run))
    return "".join(md), nm


def main():
    genome = reference()
    lines = (HERE / "library.sam").read_text().splitlines()
    header = [line for line in lines if line.startswith("@")]
    records = []
    for line in lines:
        if line.startswith("@"):
            continue
        name, flag, chrom, pos, mapq, cigar, _, _, _, seq, qual = line.split("\t")[:11]
        flag, pos, n = int(flag), int(pos), len(seq)
        assert cigar == f"{n}M" and n > MATE, (name, cigar)
        reverse = flag & 0x10 != 0
        left = (pos, seq[:MATE], qual[:MATE])
        right = (pos + n - MATE, seq[n - MATE :], qual[n - MATE :])
        # The first read starts at the 5' end of the molecule: on the left for a
        # forward read, on the right for a reverse one.
        first, last = (right, left) if reverse else (left, right)
        for mate, other, number, is_reverse in (
            (first, last, 0x40, reverse),
            (last, first, 0x80, not reverse),
        ):
            mate_pos, mate_seq, mate_qual = mate
            flags = 0x1 | 0x2 | number
            flags |= 0x10 if is_reverse else 0
            flags |= 0x20 if not is_reverse else 0
            md, nm = md_and_nm(mate_seq, genome[mate_pos - 1 : mate_pos - 1 + MATE])
            tlen = n if mate_pos < other[0] else -n
            records.append(
                (
                    mate_pos,
                    number,
                    "\t".join(
                        [
                            name,
                            str(flags),
                            chrom,
                            str(mate_pos),
                            mapq,
                            f"{MATE}M",
                            "=",
                            str(other[0]),
                            str(tlen),
                            mate_seq,
                            mate_qual,
                            f"NM:i:{nm}",
                            f"MD:Z:{md}",
                        ]
                    ),
                )
            )
    records.sort(key=lambda record: (record[0], record[1], record[2]))
    with open(HERE / "library_pairs.sam", "w") as out:
        for line in header:
            out.write(line + "\n")
        out.write("@CO\tlibrary.sam cut into pairs by make_pairs.py\n")
        for _, _, record in records:
            out.write(record + "\n")


if __name__ == "__main__":
    main()
