#!/bin/bash
# Compares pmd-mask 0.3.2 with `trim --only-damage` on real data, and what
# pmd-mask makes of the misincorporation.txt of mapDamage and of this tool.
# Writes results.tsv next to this script. See docs/decisions/0038-differential-reads.md.
#
# pmd-mask has no container, so it is built from its source at a fixed commit.
# Needs Docker, cargo with a C compiler for htslib, samtools, python3, the
# network, and the datasets of `cargo xtask data fetch`.
#
# Usage: tests/validation/pmd-mask/run.sh WORKING_DIRECTORY
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../../.." && pwd)
work=$(mkdir -p "$1" && cd "$1" && pwd)
commit=140389c256f9bd8a696679c0348d8f6e6d72da77 # v0.3.2
data=$root/data/cache/datasets
tool=$root/target/release/damageprofiler-rs
(cd "$root" && cargo build --release --locked --quiet)
mapdamage=$(python3 -c 'import sys, tomllib
tool = tomllib.load(open(sys.argv[1], "rb"))["tools"]["mapdamage"]
print(tool["image"] + "@" + tool["digest"])' "$root/reference-tools/manifest.toml")

cd "$work"
if [ ! -d source ]; then
    git clone --quiet https://github.com/MaelLefeuvre/pmd-mask source
fi
git -C source checkout --quiet "$commit"
cargo build --release --locked --quiet --manifest-path source/Cargo.toml --target-dir built
pmd_mask=$work/built/release/pmd-mask

cp "$data/mammoth-mt-reference/Mammoth_MT_Krause.fasta" reference.fa
samtools faidx reference.fa
printf 'library\tthreshold\tstrand\tlength_left\tlength_right\treads\tsame\tsame_with_lengths_swapped\twith_indels\tsame_with_indels\n' > results.tsv
for name in JK2782 JK2802; do
    folder=$(printf '%s' "$name" | tr '[:upper:]' '[:lower:]')-mammoth-mt
    # pmd-mask cannot take reads that are not mapped.
    samtools view -b -F 4 -o "$name.bam" "$data/$folder/$name.mapped.bam"
    "$tool" profile -i "$name.bam" -r reference.fa -o "$name.ours" --emit mapdamage-2.2.3 --no-plots --no-report
    docker run --rm --network none --platform linux/amd64 --user "$(id -u):$(id -g)" -e HOME=/tmp \
        -v "$work:/work" -w /work "$mapdamage" mapDamage -i "$name.bam" -r reference.fa \
        -d "$name.theirs" --no-stats > "$name.mapdamage.log" 2>&1
    for threshold in 0.01 0.02 0.05 0.1; do
        for side in ours theirs; do
            table=$name.$side
            [ "$side" = ours ] && table=$table/compat/mapdamage/results_$name
            "$pmd_mask" --quiet -f reference.fa -b "$name.bam" -m "$table/misincorporation.txt" \
                -t "$threshold" -M "$side.lengths" -O sam -o "$side.sam"
        done
        # The table of this tool has to give the same as that of mapDamage.
        cmp ours.lengths theirs.lengths
        cmp ours.sam theirs.sam
        while read -r _ strand five three; do
            [ "$strand" = + ] && flag=-F || flag=-f
            samtools view "$flag" 16 -o masked.sam theirs.sam
            samtools view -b "$flag" 16 -o strand.bam "$name.bam"
            # The first position that is not masked, from 1.
            left=$((five - 1)) right=$((three - 1))
            for order in given swapped; do
                [ "$order" = given ] && lengths=("$left" "$right") || lengths=("$right" "$left")
                "$tool" trim -i strand.bam -r reference.fa -o "$order.sam" --only-damage \
                    --length-5p "${lengths[0]}" --length-3p "${lengths[1]}" 2> "$order.log"
            done
            python3 "$here/compare.py" masked.sam given.sam swapped.sam "$name" "$threshold" "$strand" \
                "$left" "$right" >> results.tsv
        done < <(tail -n +2 theirs.lengths)
    done
done
cp results.tsv "$here/results.tsv"
