#!/usr/bin/env bash
# Lists the block compression methods each prepared CRAM file really uses, so the
# correctness table says which codecs were exercised. Output: results/codecs.tsv.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
w="$root/data/cache/io-spike/work"
res="$root/spikes/io-library/results"
mkdir -p "$res"

{
  printf 'file\tcontainers\tmethods\n'
  for f in "$w"/*.cram; do
    report="$(samtools cram-size -v "$f")"
    methods="$(awk '$1 == "BLOCK" && $2 != "CORE" {print $6}' <<<"$report" | sort -u | paste -sd, -)"
    containers="$(awk '/^Number of containers/ {print $4}' <<<"$report")"
    printf '%s\t%s\t%s\n' "$(basename "$f")" "$containers" "$methods"
  done
} > "$res/codecs.tsv"
cat "$res/codecs.tsv"
