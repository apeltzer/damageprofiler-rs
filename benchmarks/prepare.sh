#!/bin/bash
# Makes the inputs of the benchmark from the downloads of data/datasets.toml.
# `cargo xtask bench prepare` runs it in the environment `data`, in the folder
# of the input, where it leaves reads.bam, reference.fa and reference.fa.fai.
# The recipes follow the supplement of the DamageProfiler paper; see
# docs/decisions/0041-benchmark-inputs.md.
#
# DATA   folder of the downloads
# SHARED folder for reference genomes with their bwa index, used by several inputs
#
# Usage: prepare.sh map single|trim|merge|pairs REFERENCE READS...
#        prepare.sh archive REFERENCE ARCHIVE
#        prepare.sh subsample INPUT READS
#        prepare.sh cram INPUT
set -euo pipefail
export LC_ALL=C
threads=${THREADS:-12}
recipe=$1
shift

# reference DATASET: the genome in $SHARED.
reference() {
    genome=$SHARED/$1.fa
    if [ ! -e "$genome.done" ]; then
        mkdir -p "$SHARED"
        : > "$genome"
        for file in "$DATA/$1"/*; do
            case $file in
            # The file of hs37d5 ends with bytes that gzip warns about.
            *.gz) gunzip -c "$file" >> "$genome" || [ $? = 2 ] ;;
            *) grep -v '^$' "$file" >> "$genome" ;;
            esac
        done
        samtools faidx "$genome"
        touch "$genome.done"
    fi
}

# Its index for bwa, which takes an hour or more for a large genome.
index() {
    if [ ! -e "$genome.indexed" ]; then
        bwa index -b 200000000 "$genome"
        touch "$genome.indexed"
    fi
}

# The sequences that the header of reads.bam names, in its order.
own_reference() {
    samtools view -H reads.bam | awk -F'[\t:]' '$1 == "@SQ" { print $3 }' > names.txt
    samtools faidx -r names.txt -o reference.fa "$genome"
    samtools faidx reference.fa
}

# reads FILE: reads of an archive or a FASTQ file as FASTQ files in `fastq`.
reads() {
    mkdir -p fastq
    case $1 in
    *.fastq.gz) cp "$DATA/$1" fastq/ ;;
    *) fasterq-dump --split-3 --threads "$threads" --temp fastq --outdir fastq "$DATA/$1" ;;
    esac
}

# finish: sorts SAM, keeps what the paper kept, and removes duplicates.
finish() {
    samtools view -u -F 4 -q 25 - | samtools sort -@ 4 -m 2G -o sorted.bam -
    picard -Xmx24g MarkDuplicates -INPUT sorted.bam -OUTPUT reads.bam -METRICS_FILE duplicates.txt \
        -REMOVE_DUPLICATES true -VALIDATION_STRINGENCY LENIENT -QUIET true
    own_reference
}

group='@RG\tID:reads\tSM:reads\tLB:reads\tPL:ILLUMINA'
aln() { bwa aln -n 0.01 -l 1024 -o 2 -t "$threads" "$genome" "$1" > "$2"; }

case $recipe in
map)
    layout=$1
    reference "$2"
    index
    shift 2
    for file in "$@"; do reads "$file"; done
    shopt -s nullglob
    files=(fastq/*.fastq fastq/*.fastq.gz)
    # Of pairs. Several runs of a library are taken together.
    first=(fastq/*_1.fastq fastq/*_1.fastq.gz)
    second=(fastq/*_2.fastq fastq/*_2.fastq.gz)
    trim=(AdapterRemoval --trimns --trimqualities --minlength 30)
    case $layout in
    # Reads that were trimmed or merged before they were archived.
    single) cat "${files[@]}" > all.fastq ;;
    trim)
        "${trim[@]}" --threads "$threads" --basename trimmed --file1 "${files[@]}"
        mv trimmed.truncated all.fastq
        ;;
    pairs) "${trim[@]}" --threads "$threads" --basename trimmed --file1 "${first[@]}" --file2 "${second[@]}" ;;
    merge)
        # Where two mates disagree with the same quality, AdapterRemoval picks a
        # base at random, and it takes a seed with one thread only.
        jobs=()
        for n in "${!first[@]}"; do
            "${trim[@]}" --collapse --minalignmentlength 10 --seed 7 --basename "trimmed$n" \
                --file1 "${first[$n]}" --file2 "${second[$n]}" &
            jobs+=($!)
        done
        for job in "${jobs[@]}"; do wait "$job"; done
        cat trimmed*.collapsed trimmed*.collapsed.truncated > all.fastq
        ;;
    esac
    if [ "$layout" = pairs ]; then
        aln trimmed.pair1.truncated 1.sai
        aln trimmed.pair2.truncated 2.sai
        bwa sampe -r "$group" "$genome" 1.sai 2.sai trimmed.pair1.truncated trimmed.pair2.truncated | finish
    else
        aln all.fastq 1.sai
        bwa samse -r "$group" "$genome" 1.sai all.fastq | finish
    fi
    ;;
archive)
    # The alignments of a submitted BAM file from its copy in the Sequence Read
    # Archive. That copy has no read names and no MD tags: reads are numbered,
    # and samtools writes the tags anew.
    reference "$1"
    archive=$DATA/$2
    export genome archive
    sam-dump --header "$archive" 2> /dev/null | awk '!/^@/ { exit } { print }' > header.sam || true
    awk -F'[\t:]' '$1 == "@SQ" { print $3 }' header.sam > sequences.txt
    mkdir -p parts
    part() {
        set -euo pipefail
        sam-dump --no-header --aligned-region "$2" "$archive" | cat header.sam - |
            samtools calmd -b - "$genome" > "parts/$1.bam" 2> "parts/$1.log"
    }
    export -f part
    awk '{ printf "%03d %s\n", NR, $1 }' sequences.txt | xargs -P "$threads" -L 1 bash -c 'part "$@"' _
    samtools cat -o reads.bam parts/*.bam
    own_reference
    ;;
subsample)
    # A share of the reads of another input, chosen by name with a fixed seed.
    share=$(samtools view -@ 4 -c "../$1/reads.bam" | awk -v want="$2" '{ printf "%.9f", want / $1 }')
    samtools view -@ "$threads" -b --subsample "$share" --subsample-seed 7 -o reads.bam "../$1/reads.bam"
    cp "../$1/reference.fa" "../$1/reference.fa.fai" .
    ;;
cram)
    # Under the name of the other inputs, so that the commands are the same: the
    # tools go by the content of a file.
    cp "../$1/reference.fa" "../$1/reference.fa.fai" .
    samtools view -@ "$threads" -C -T reference.fa --output-fmt-option version=3.0 -o reads.bam "../$1/reads.bam"
    ;;
*)
    echo "no recipe $recipe" >&2
    exit 2
    ;;
esac
# Everything else is an intermediate file.
find . -mindepth 1 -maxdepth 1 ! -name reads.bam ! -name reference.fa ! -name reference.fa.fai \
    ! -name duplicates.txt ! -name '*.log' -exec find {} -delete \;
