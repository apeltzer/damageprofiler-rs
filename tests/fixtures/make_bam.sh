#!/usr/bin/env bash
# Writes BAM copies of some SAM fixtures, for the tests that read the same
# records from both formats, and one bgzip-compressed SAM file. Needs samtools
# and bgzip (the stored files were written by
# samtools 1.25). No @PG line is added, so the files do not record the command.
#
# Usage: tests/fixtures/make_bam.sh        (from the repository root)
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p bam
for name in flags indels softclip two_refs md_shapes header_only single_fwd fields; do
    samtools view --no-PG -b -o "bam/${name}.bam" "${name}.sam"
done
# SAM text in BGZF blocks, as `bgzip` and `samtools view -O sam,level=6` write it.
bgzip -c basic.sam > bam/basic.sam.gz
