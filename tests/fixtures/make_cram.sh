#!/usr/bin/env bash
# Writes CRAM copies of some SAM fixtures, for the tests that read the same
# records from both formats. Needs samtools, bgzip and python3 (the stored
# files were written by samtools 1.25). No @PG line is added, so the files do
# not record the command.
#
# samtools writes the path of the reference into the header of a CRAM file
# (@SQ UR), whatever the header says before. The path is taken out again with
# `samtools reheader`, which leaves the records as they are.
#
# Usage: tests/fixtures/make_cram.sh        (from the repository root)
#
# Files of other programs than this samtools are written by make_cram_others.sh.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p cram
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# cram NAME SAM FASTA [OPTION...]: cram/NAME.cram from SAM.sam, with the options
# of the CRAM writer of samtools. FASTA is `-` for a file without reference.
# SAM.sam is a fixture, or a file that was made here.
cram() {
    local name=$1 sam=$2.sam fasta=$3
    shift 3
    if [ -f "$work/$sam" ]; then
        sam=$work/$sam
    fi
    local options=()
    for option in "$@"; do
        options+=(--output-fmt-option "$option")
    done
    if [ "$fasta" != - ]; then
        # samtools writes an index next to a FASTA file that has none, so it
        # gets a copy.
        cp "$fasta" "$work/$fasta"
        options+=(-T "$work/$fasta")
    fi
    # To standard output: the first bytes of a CRAM file hold the beginning of
    # the name it was written under.
    samtools view --no-PG -C "${options[@]}" "$sam" > "$work/with_path.cram"
    samtools view --no-PG -H "$work/with_path.cram" > "$work/header.sam"
    if grep -q 'UR:' "$work/header.sam"; then
        awk '{ sub(/\tUR:[^\t]*/, ""); print }' "$work/header.sam" > "$work/new_header.sam"
        samtools reheader --no-PG "$work/new_header.sam" "$work/with_path.cram" \
            > "cram/$name.cram"
    else
        # A file without reference has no path in it.
        cp "$work/with_path.cram" "cram/$name.cram"
    fi
}

# The same 60 reads in every way samtools can pack them.
cram basic.v30 basic ref1.fa version=3.0
cram basic.v31 basic ref1.fa version=3.1
cram basic.v31.fast basic ref1.fa version=3.1 fast
cram basic.v31.small basic ref1.fa version=3.1 small
cram basic.v31.archive basic ref1.fa version=3.1 archive level=9
cram basic.v30.bzip2-lzma basic ref1.fa version=3.0 use_bzip2=1 use_lzma=1 level=9
# Seven reads in a slice and three slices in a container: three containers.
cram basic.slices basic ref1.fa version=3.0 seqs_per_slice=7 slices_per_container=3
# The reference inside the file, and no reference at all: both are read
# without a FASTA file.
cram basic.embedded basic ref1.fa embed_ref=1
cram basic.no_ref basic - no_ref=1
# MD and NM kept as tags; a CRAM writer drops them otherwise.
cram basic.store_md basic ref1.fa store_md=1 store_nm=1

# A block that is packed with LZMA. samtools packs a block with what makes it
# smallest, and for the small fixtures that is never LZMA. So: 340 unmapped
# reads of 100 bases from a fixed sequence of numbers, and the same bases
# again under other names. The repeat is 34,000 bases back, farther than gzip
# looks and of no use to rANS, and LZMA packs the bases to half of what the
# others do. The SAM file is kept compressed, for its size.
python3 - "$work/long_repeat.sam" <<'PYTHON'
import sys
x = 20261219
def base():
    global x
    x = (x * 1103515245 + 12345) % (1 << 31)
    return "ACGT"[(x >> 16) & 3]
reads = ["".join(base() for _ in range(100)) for _ in range(340)]
lines = ["@HD\tVN:1.6\tSO:unsorted",
         "@CO\tUnmapped reads whose bases repeat after 34,000 bases, for a CRAM file "
         "with blocks that LZMA packs best. Written by make_cram.sh."]
for half in "ab":
    for number, bases in enumerate(reads):
        lines.append(f"{half}{number:03}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t*")
with open(sys.argv[1], "w") as out:
    out.write("\n".join(lines) + "\n")
PYTHON
bgzip -c "$work/long_repeat.sam" > long_repeat.sam.gz
cram long_repeat.v30.lzma long_repeat - version=3.0 use_lzma=1 level=9

# Other shapes of reads.
for name in flags indels softclip only_unmapped header_only single_fwd single_rev; do
    cram "$name" "$name" ref1.fa
done
cram gi gi gi.fa
# Base qualities of every value, as each version packs them at its best.
cram qualities qualities ref1.fa
cram qualities.v30.small qualities ref1.fa version=3.0 small level=9
cram qualities.v31.archive qualities ref1.fa version=3.1 archive level=9
# Reads that reach beyond the last base of their reference sequence.
cram beyond_end beyond_end ref1.fa
# A reference in lowercase, and reads that differ from it.
cram no_md_masked no_md_masked masked.fa
# The same with the reference inside the file. samtools puts it there in
# uppercase, so the reads are as from the file above.
cram no_md_masked.embedded no_md_masked masked.fa embed_ref=1
cram md_shapes md_shapes masked.fa
# Reads on two sequences, in slices for one sequence each and in one slice for
# both.
cram two_refs two_refs two_refs.fa
cram two_refs.one_slice two_refs two_refs.fa multi_seq_per_slice=1
# Reads beyond the ends of both, the same two ways.
cram beyond_ends beyond_ends two_refs.fa
cram beyond_ends.one_slice beyond_ends two_refs.fa multi_seq_per_slice=1
# Pairs, the same two ways.
cram pairs pairs two_refs.fa
cram pairs.one_slice pairs two_refs.fa multi_seq_per_slice=1
