#!/usr/bin/env bash
# Writes cram/indexes.tsv: for every CRAM fixture the index that samtools
# writes for it, as text. A line is the name of the file and the six numbers
# of a line of the index (.crai): the reference sequence of a slice, its
# first position, how many positions it covers, where its container begins
# in the file, where the slice begins in the container, and its size.
#
# The tests make index files of these lines and read the fixtures by them.
# One text file takes the place of 150 index files of 100 bytes.
#
# samtools does not index every file: not those of old htsjdk whose slices
# hold reads of several sequences, and not two files of Picard that it takes
# for unsorted. These are named in lines that begin with `#`.
#
# Needs samtools (the stored file was written by samtools 1.25).
#
# Usage: tests/fixtures/make_cram_indexes.sh        (from the repository root)
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

{
    echo "# Written by make_cram_indexes.sh with $(samtools --version | head -n 1)."
    for file in cram/*.cram cram/others/*.cram; do
        name=${file#cram/}
        if samtools index -o "$work/index.crai" "$file" 2> "$work/errors"; then
            gzip -dc "$work/index.crai" | sed "s|^|$name	|"
        else
            echo "# not indexed: $name: $(head -n 1 "$work/errors" | sed 's/^\[[^]]*\] *//')"
        fi
    done
} > cram/indexes.tsv
