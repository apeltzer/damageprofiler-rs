#!/usr/bin/env bash
# Decodes every prepared file with samtools, noodles and rust-htslib, prints the records
# as SAM text and compares the three. samtools 1.25 is the reference. Two comparisons per
# library: every byte, and with the MD and NM tags removed, because a CRAM writer drops
# those tags and a reader may or may not regenerate them.
set -uo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
w="$root/data/cache/io-spike/work"
bin="$root/spikes/io-library/target/release"
mkdir -p "$root/spikes/io-library/results"
out="$root/spikes/io-library/results/correctness.tsv"

sha() { shasum -a 256 | cut -c1-16; }
strip() { sed -E $'s/\t(MD:Z|NM:i):[^\t]*//g'; }
verdict() { # <expected> <got> <exit status>
  if [[ "$3" != "0" ]]; then echo "error"; elif [[ "$1" == "$2" ]]; then echo "same"; else echo "differs"; fi
}

printf 'file\trecords\tsamtools_with_md\tnoodles_exact\tnoodles_without_md_nm\tnoodles_with_md\thtslib_exact\thtslib_without_md_nm\n' > "$out"
for f in ancient21.bam ancient21.v30.cram ancient21.v30.bzip2-lzma.cram ancient21.v31.cram ancient21.v31.fast.cram \
         ancient21.v31.small.cram ancient21.v31.archive.cram ancient21.v31.archive9.cram ancient21.v31.embed.cram \
         ancient21.v31.store-md.cram ancient.v30.noref.cram ancient.v31.noref.cram ancient.v31.noref.archive.cram \
         modern.bam modern.v30.cram modern.v31.cram modern.v31.archive.cram; do
  ref=()
  case "$f" in
    *embed*|*noref*|*.bam) ;;
    ancient21.*) ref=(--reference "$w/GRCh37.chr21.fa") ;;
    modern.*) ref=(--reference "$w/GRCh37.chr20.fa") ;;
  esac
  sref=(); [[ ${#ref[@]} -gt 0 ]] && sref=(-T "${ref[1]}")
  t="$(mktemp -d)"
  samtools view ${sref[@]+"${sref[@]}"} "$w/$f" > "$t/s.sam"
  "$bin/spike-noodles" view "$w/$f" ${ref[@]+"${ref[@]}"} > "$t/n.sam" 2> "$t/n.err"; nrc=$?
  "$bin/spike-htslib" view "$w/$f" ${ref[@]+"${ref[@]}"} 2> "$t/h.err" | grep -v '^@' > "$t/h.sam"; hrc=${PIPESTATUS[0]}
  s=$(sha < "$t/s.sam"); ss=$(strip < "$t/s.sam" | sha)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$f" "$(wc -l < "$t/s.sam" | tr -d ' ')" \
    "$(grep -c $'\tMD:Z:' "$t/s.sam")" \
    "$(verdict "$s" "$(sha < "$t/n.sam")" "$nrc")" "$(verdict "$ss" "$(strip < "$t/n.sam" | sha)" "$nrc")" \
    "$(grep -c $'\tMD:Z:' "$t/n.sam")" \
    "$(verdict "$s" "$(sha < "$t/h.sam")" "$hrc")" "$(verdict "$ss" "$(strip < "$t/h.sam" | sha)" "$hrc")" >> "$out"
  [[ -s "$t/n.err" ]] && { echo "noodles on $f: $(head -c 300 "$t/n.err")" >&2; }
  [[ -s "$t/h.err" ]] && { echo "htslib on $f: $(head -c 300 "$t/h.err")" >&2; }
  rm -rf "$t"
done
column -t -s $'\t' "$out"
