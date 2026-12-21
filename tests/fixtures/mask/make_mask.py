#!/usr/bin/env python3
"""Writes `library_mask.bed`, `library_mask_apart.bed` and `between.bed`: positions of `library.fa` to be masked, as a capture panel's SNPs.

Inputs only. Expected outputs are never produced here.

`library_mask.bed` has

- one position every 37 bases, from position 7 on, as the sites of a SNP panel;
- two stretches of 31 and 10 positions;
- three stretches that overlap or touch, which join into one of 40 positions;
- a comment line and a track line, which BED files may have.

`library_mask_apart.bed` has those of its regions that follow no `C` and
come before no `G` of the reference: next to them, PMDtools' CpG context,
which it takes from the bases of the read (D-27), is that of the reference.

`between.bed` has two lines whose start and end are equal, which have no
position: `bedtools maskfasta` masks the positions on both sides of each
(D-35).

Usage: python3 make_mask.py   (from tests/fixtures/mask)
"""

from pathlib import Path

HERE = Path(__file__).resolve().parent
regions = [(position, position + 1) for position in range(7, 4000, 37)]
regions += [(1200, 1231), (3000, 3010), (2500, 2520), (2510, 2530), (2530, 2540)]
regions.sort()


def write(name, chosen):
    lines = ["# sites of a made-up panel on chrL of library.fa", 'track name="mask"']
    lines += [f"chrL\t{start}\t{end}\tsite{index}" for index, (start, end) in enumerate(chosen)]
    (HERE / name).write_text("\n".join(lines) + "\n")


write("library_mask.bed", regions)

fasta = (HERE.parent / "library.fa").read_text().splitlines()
sequence = "".join(line for line in fasta if not line.startswith(">")).upper()


def apart(region):
    start, end = region
    return (start == 0 or sequence[start - 1] != "C") and (end >= len(sequence) or sequence[end] != "G")


# The stretches that join are kept or left out together.
joined = [(2500, 2540)]
kept = [
    region
    for region in regions
    if apart(next((j for j in joined if j[0] <= region[0] and region[1] <= j[1]), region))
]
write("library_mask_apart.bed", kept)

(HERE / "between.bed").write_text("chrL\t20\t20\tbetween19and20\nchrL\t3500\t3500\tbetween3499and3500\n")
