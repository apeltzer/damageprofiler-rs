#!/usr/bin/env bash
# Downloads the public test data for the I/O library spike and derives the files the
# comparison runs on. Needs curl, shasum and samtools 1.25. Everything lands in
# data/cache/io-spike/, which is ignored by git. Rerunning skips finished downloads.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
d="$root/data/cache/io-spike"
mkdir -p "$d"/{jk2067,hg00096,grch37_chr20,grch37_chr21,work}

fetch() { # <sha256> <target> <url>
  if [[ ! -f "$2" ]]; then curl -sfL --max-time 1800 -o "$2" "$3"; fi
  echo "$1  $2" | shasum -a 256 -c - >/dev/null || { echo "checksum mismatch: $2" >&2; exit 1; }
}

# Ancient human, bwa aln, single-end, mean length 48.5, 125,285 reads across the genome.
fetch 03d25b27c269d6f86e0ce8b9866fe641cc46ce674dc0f67740af53f3a673735c "$d/jk2067/JK2067.bam" \
  https://raw.githubusercontent.com/nf-core/test-datasets/eager/testdata/Human/bam/JK2067.bam
# Modern human, 1000 Genomes low coverage, paired-end 100 bases, 2,931,500 reads on chromosome 20.
fetch 56b2017d3817c22f9853464a977775bf1b73fcf9dfc374148ac0913a02347327 "$d/hg00096/HG00096.chrom20.bam" \
  http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data/HG00096/alignment/HG00096.chrom20.ILLUMINA.bwa.GBR.low_coverage.20120522.bam
# GRCh37 chromosomes 20 and 21; their lengths match the @SQ lines of both BAM files.
fetch 67a8ad2e59bd707a05d5addc964acc6f6c3813a71a4dc71afaedc102a9e123c1 "$d/grch37_chr20/chr20.fa.gz" \
  https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.20.fa.gz
fetch 392e9acfdeb62a72a97fead0037362646958a78c59bdacf8448ee6481d8e479a "$d/grch37_chr21/chr21.fa.gz" \
  https://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.chromosome.21.fa.gz

w="$d/work"
for c in 20 21; do
  gunzip -c "$d/grch37_chr$c/chr$c.fa.gz" > "$w/GRCh37.chr$c.fa"
  samtools faidx "$w/GRCh37.chr$c.fa"
done

# Throughput input with ancient-DNA read structure: the ancient BAM 100 times over, 12.5 million reads.
for _ in $(seq 100); do echo "$d/jk2067/JK2067.bam"; done | xargs samtools cat -o "$w/ancient.x100.bam"
ln -sf "$d/hg00096/HG00096.chrom20.bam" "$w/modern.bam"

# Ancient reads on chromosome 21, so a matching reference exists for reference-based CRAM.
[[ -f "$d/jk2067/JK2067.bam.bai" ]] || samtools index "$d/jk2067/JK2067.bam"
# The header is cut down to that one sequence: with the other @SQ lines present and no M5
# tags, samtools cannot resolve them against a one-chromosome FASTA and falls back to
# storing the reads without a reference.
samtools view -h "$d/jk2067/JK2067.bam" 21 | awk '!/^@SQ/ || /\tSN:21\t/' | samtools view -b -o "$w/ancient21.bam" -

cram() { # <output> <reference or -> <input> <format options>
  if [[ "$2" == "-" ]]; then samtools view -C -O "cram,$4" -o "$w/$1" "$3"
  else samtools view -C -T "$2" -O "cram,$4" -o "$w/$1" "$3"; fi
}
a="$w/ancient21.bam"; ra="$w/GRCh37.chr21.fa"
cram ancient21.v30.cram            "$ra" "$a" version=3.0
cram ancient21.v30.bzip2-lzma.cram "$ra" "$a" version=3.0,use_bzip2,use_lzma
cram ancient21.v31.cram            "$ra" "$a" version=3.1
cram ancient21.v31.fast.cram       "$ra" "$a" version=3.1,fast
cram ancient21.v31.small.cram      "$ra" "$a" version=3.1,small
cram ancient21.v31.archive.cram    "$ra" "$a" version=3.1,archive
cram ancient21.v31.archive9.cram   "$ra" "$a" version=3.1,archive,level=9
cram ancient21.v31.embed.cram      "$ra" "$a" version=3.1,embed_ref=1
cram ancient21.v31.store-md.cram   "$ra" "$a" version=3.1,store_md=1,store_nm=1
# The whole ancient BAM without a reference: reads on every chromosome, bases stored verbatim.
cram ancient.v30.noref.cram         - "$d/jk2067/JK2067.bam" version=3.0,no_ref=1
cram ancient.v31.noref.cram         - "$d/jk2067/JK2067.bam" version=3.1,no_ref=1
cram ancient.v31.noref.archive.cram - "$d/jk2067/JK2067.bam" version=3.1,no_ref=1,archive
m="$w/modern.bam"; rm="$w/GRCh37.chr20.fa"
cram modern.v30.cram         "$rm" "$m" version=3.0
cram modern.v31.cram         "$rm" "$m" version=3.1
cram modern.v31.archive.cram "$rm" "$m" version=3.1,archive

ls -l "$w" | awk 'NR>1 {print $5, $9}'
