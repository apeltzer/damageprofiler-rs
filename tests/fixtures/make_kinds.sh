#!/usr/bin/env bash
# Writes the `kinds` fixtures: reads of each kind of library as BAM, from the
# SAM text that make_kinds.py writes. Needs python3 and samtools (the stored
# files were written by samtools 1.25). No @PG line is added, so the files do
# not record the command.
#
# Usage: tests/fixtures/make_kinds.sh        (from the repository root)
set -euo pipefail
cd "$(dirname "$0")"
sam=$(mktemp -d)
trap 'rm -rf "$sam"' EXIT
python3 make_kinds.py library.fa "$sam"
mkdir -p kinds
for file in "$sam"/*.sam; do
    name=$(basename "$file" .sam)
    samtools view --no-PG -b -o "kinds/${name}.bam" "$file"
done
# Two kinds in one file, each in a read group named after its file.
samtools merge --no-PG -r -o kinds/mixed.bam kinds/ds_none.bam kinds/ss_none.bam
