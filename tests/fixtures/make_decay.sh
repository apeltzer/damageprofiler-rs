#!/usr/bin/env bash
# Writes the `decay` fixture as an indexed BAM file, from the SAM text that
# make_decay.py writes. Needs python3 and samtools (the stored files were
# written by samtools 1.25). No @PG line is added.
#
# Usage: tests/fixtures/make_decay.sh        (from the repository root)
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p decay
python3 make_decay.py | samtools view --no-PG -b -o decay/decay.bam -
samtools index decay/decay.bam
