#!/usr/bin/env python3
"""Writes small FASTA files whose lines are laid out in ways that real files
have: blank lines at the end of a sequence or of the file, Windows line
endings, no final line feed, and two layouts that an index cannot describe.
samtools faidx is recorded on each of them in tests/golden/samtools/faidx-*,
and the index that damageprofiler-rs builds in memory is compared with it.

Run from this directory: python3 make_layouts.py
"""

LAYOUTS = {
    # The mammoth mitochondrial reference of the test data ends like this.
    "trailing_blank": ">s1 a description\nACGTACGT\nACGTACGT\nACG\n\n",
    "trailing_blanks": ">s1\nACGTACGT\nACGTAC\n\n\n\n",
    "blank_between": ">s1\nACGTACGT\nACGT\n\n>s2\nGGGGCCCC\nGG\n",
    "blank_after_full_line": ">s1\nACGTACGT\nACGTACGT\n\n>s2\nACGTACGT\n",
    "single_lines": ">s1\nACGTAC\n\n>s2\nAC\n",
    "crlf_trailing_blank": ">s1\r\nACGTACGT\r\nACG\r\n\r\n",
    "no_final_newline": ">s1\nACGTACGT\nACG",
    "spaces_line": ">s1\nACGTACGT\nACG\n   \n",
    # Layouts that no index line can describe.
    "blank_inside": ">s1\nACGTACGT\n\nACGTACGT\n",
    "short_inside": ">s1\nACGTACGT\nACGT\nACGTACGT\n",
    "longer_later": ">s1\nACGT\nACGTACGT\n",
}

for name, text in LAYOUTS.items():
    with open(f"{name}.fa", "w", newline="") as out:
        out.write(text)
