#!/usr/bin/env bash
# Writes CRAM copies of some SAM fixtures with other programs than the samtools
# of make_cram.sh, for the test that a CRAM file gives the records of the SAM
# file it was written from, whoever wrote it. The files go to cram/others and
# are named <fixture>.<writer>.cram.
#
# The writers run in containers that are pinned by digest, as linux/amd64.
# Needs docker, and samtools for the BAM files and FASTA indexes that some of
# the writers want.
#
# Usage: tests/fixtures/make_cram_others.sh        (from the repository root)
set -euo pipefail
cd "$(dirname "$0")"
out=cram/others
mkdir -p "$out"
# The containers see /in and /out, so no path of this machine gets into a file.
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/in" "$work/out"

# The fixtures and the FASTA file each was made for.
fixtures=(basic:ref1.fa flags:ref1.fa indels:ref1.fa softclip:ref1.fa
    qualities:ref1.fa
    beyond_end:ref1.fa beyond_ends:two_refs.fa two_refs:two_refs.fa
    pairs:two_refs.fa no_md_masked:masked.fa)
for fasta in ref1.fa two_refs.fa masked.fa; do
    cp "$fasta" "$work/in/"
    samtools faidx "$work/in/$fasta"
done
for fixture in "${fixtures[@]}"; do
    name=${fixture%%:*}
    cp "$name.sam" "$work/in/"
    samtools view --no-PG -b -o "$work/in/$name.bam" "$name.sam"
done

quay=quay.io/biocontainers
# run_in IMAGE COMMAND...: runs the command in the image.
run_in() {
    local image=$1
    shift
    docker run --rm -i --platform linux/amd64 \
        -v "$work/in:/in:ro" -v "$work/out:/out" "$quay/$image" "$@"
}
# each IMAGE SCRIPT: runs the shell script in the image once for all fixtures,
# with $name and $fasta set for each.
each() {
    local image=$1 script=$2 list=""
    for fixture in "${fixtures[@]}"; do
        list+="${fixture%%:*} ${fixture#*:}"$'\n'
    done
    printf '%s' "$list" | run_in "$image" sh -c \
        "set -e; while read -r name fasta; do $script < /dev/null; done"
}

# samtools as it was: 1.3.1, 1.9, 1.10 and 1.16.1.
# Tags 1.3.1--h60f3df9_12, 1.9--h46bd0b3_0, 1.10--h9402c20_0, 1.16.1--h00cdaf9_2.
samtools_of() {
    each "samtools@sha256:$2" \
        "samtools view -C -T /in/\$fasta -o /out/\$name.samtools-$1.cram /in/\$name.sam"
}
samtools_of 1.3.1 31b6202c9de335d9fe13cf276eb7d162f24b1b6408f1b3c11620703fe257dce9
samtools_of 1.9 7a4fcfaee1dc3aaad92d7f0870605b2ede3c9da4d578144902055e20adf160cf
samtools_of 1.10 67c25496a1bac88252aee5f15bc748e62b1c6d938e03ad8cf164f86b7667fdcb
samtools_of 1.16.1 85f48a5a15fa523ba0edf3797f9e127f56e1ee4ef1d6dc90a757a53498a27c3e

# htsjdk, through Picard 2.18.9, 2.27.4 and 3.5.0, each with the htsjdk that
# it comes with. Tags 2.18.9--0, 2.27.4--hdfd78af_1, 3.5.0--hdfd78af_1.
picard_of() {
    each "picard@sha256:$2" \
        "picard SamFormatConverter I=/in/\$name.sam O=/out/\$name.picard-$1.cram \
            R=/in/\$fasta VALIDATION_STRINGENCY=LENIENT QUIET=true VERBOSITY=ERROR"
}
picard_of 2.18.9 8e0036470b478129a6a6bc1feaafd14ad813273b451c5f0b9331ddaaf05669e6
picard_of 2.27.4 cc036b7ba3175340ab43902ad4bd9beaddf83348a45382ba8dd642dfecda7cd9
picard_of 3.5.0 8ae6bc66915496b7813df62218985f1b32cd4267b3703b9f3e66e6d4d493aa6d

# scramble of io_lib 1.15.1. Tag
# 1.15.1--hfc9290b_0. Versions 3.0 and 3.1 as they come; 3.0 with bzip2 and
# lzma at the highest level, which makes it choose them; 3.1 with every method
# of CRAM 3.1 on top of that (not -a: it writes a method 10 that is in no
# specification and that samtools does not read either); and 3.0 without the
# read names that it can do without.
scramble=staden_io_lib@sha256:8f17523407cb55fcde8c54e04b077ee185ae3ff481ee24af70230993e69833f9
scramble_of() {
    local variant=$1
    shift
    each "$scramble" \
        "scramble -q -I sam -O cram $* -r /in/\$fasta /in/\$name.sam /out/\$name.scramble-$variant.cram"
}
scramble_of 3.0 -V 3.0
scramble_of 3.1 -V 3.1
scramble_of 3.0-bzip2-lzma -V 3.0 -j -Z -9
scramble_of 3.1-all -V 3.1 -j -Z -f -T -9
scramble_of 3.0-no-names -V 3.0 -n
# Version 2.1, which is not read: for the test of the message.
run_in "$scramble" scramble -q -I sam -O cram -V 2.1 -r /in/ref1.fa /in/basic.sam \
    /out/basic.scramble-2.1.cram < /dev/null

# cramtools 3.0-b127. Tag 3.0.b127--hdfd78af_3. With everything kept, and as it
# writes when it is not told to keep anything: without qualities. Its option
# to keep all qualities (-Q) keeps none in this version; the description
# '*40' does.
cramtools=cramtools@sha256:2f2f49d7754e883f3053a9996575a5e1e895d0a3aa4e91d493a441d64a066b94
each "$cramtools" \
    "cramtools cram -I /in/\$name.bam -R /in/\$fasta -O /out/\$name.cramtools.cram \
        --capture-all-tags --lossy-quality-score-spec '*40' --preserve-read-names"
each "$cramtools" \
    "cramtools cram -I /in/\$name.bam -R /in/\$fasta -O /out/\$name.cramtools-lossy.cram"

cp "$work"/out/*.cram "$out/"
