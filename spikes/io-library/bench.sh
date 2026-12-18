#!/usr/bin/env bash
# Times both decoders doing the same per-record work on the prepared files.
# hyperfine 2: one warm-up, five runs, page cache warm. Raw results, including peak
# memory, go to results/*.json; summarise.py turns them into results/throughput.tsv.
set -euo pipefail

# Run from the repository root with relative paths, so the recorded commands do not
# contain the path of whoever ran them.
cd "$(dirname "$0")/../.."
w="data/cache/io-spike/work"
bin="spikes/io-library/target/release"
res="spikes/io-library/results"
mkdir -p "$res"

if [[ ! -f "$w/ancient.x100.v31.noref.cram" ]]; then
  samtools view -@8 -C -O cram,version=3.1,no_ref=1 -o "$w/ancient.x100.v31.noref.cram" "$w/ancient.x100.bam"
fi

# The two decoders must agree before any timing is worth reporting.
check() { # <file> <extra args...>
  local a b
  a="$("$bin/spike-noodles" touch "$@")"; b="$("$bin/spike-htslib" touch "$@")"
  # with_md differs on CRAM by design (noodles does not regenerate MD), so compare the rest.
  [[ "$(sed -E 's/with_md=[0-9]+ //; s/ acc=[0-9]+//' <<<"$a")" == "$(sed -E 's/with_md=[0-9]+ //; s/ acc=[0-9]+//' <<<"$b")" ]] \
    || { echo "decoders disagree on $1:"$'\n'"$a"$'\n'"$b" >&2; exit 1; }
  # Threads must not change what is decoded.
  [[ "$("$bin/spike-noodles" touch "$@" --workers 4)" == "$a" && "$("$bin/spike-htslib" touch "$@" --workers 4)" == "$b" ]] \
    || { echo "worker threads change the result on $1" >&2; exit 1; }
}

bench() { # <label> <worker counts for htslib> <worker counts for noodles> <file> <extra args...>
  local label="$1" hw="$2" nw="$3"; shift 3
  check "$@"
  local cmds=()
  for n in $hw; do cmds+=(-n "htslib workers=$n" "$bin/spike-htslib touch $* --workers $n"); done
  for n in $nw; do cmds+=(-n "noodles workers=$n" "$bin/spike-noodles touch $* --workers $n"); done
  hyperfine --warmup 1 --runs 5 --export-json "$res/$label.json" "${cmds[@]}"
}

bench bam-ancient "0 2 4 8" "0 2 4 8" "$w/ancient.x100.bam"
bench bam-modern  "0 2 4 8" "0 2 4 8" "$w/modern.bam"
# noodles' CRAM reader decodes on the calling thread only (workers=0). With workers > 0
# the spike binary runs its own container-level worker pool on the public noodles API.
bench cram30-modern         "0 4 8" "0 4 8" "$w/modern.v30.cram" --reference "$w/GRCh37.chr20.fa"
bench cram31-modern         "0 4 8" "0 4 8" "$w/modern.v31.cram" --reference "$w/GRCh37.chr20.fa"
bench cram31-archive-modern "0 4 8" "0 4 8" "$w/modern.v31.archive.cram" --reference "$w/GRCh37.chr20.fa"
bench cram31-noref-ancient  "0 4 8" "0 4 8" "$w/ancient.x100.v31.noref.cram"
# How decoding scales with the number of workers, on one file.
bench cram31-modern-scaling "1 2 4 6 8 12 16" "1 2 4 6 8 12 16" "$w/modern.v31.cram" --reference "$w/GRCh37.chr20.fa"
