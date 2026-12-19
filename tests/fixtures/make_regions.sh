#!/usr/bin/env bash
# Writes the fixtures for the reads of some places (--references, --regions):
# reads on four reference sequences as SAM, BAM and CRAM, the indexes of the
# BAM and CRAM files, the BAM file once more in many small blocks, BED files,
# and for every BED file the reads that samtools takes with it. The tests hold this tool against those lists, with
# and without an index. Everything goes to regions/.
#
# Needs samtools 1.25, bgzip and python3. The same input gives the same
# files.
#
# Usage: tests/fixtures/make_regions.sh        (from the repository root)
set -euo pipefail
cd "$(dirname "$0")"
out=regions
mkdir -p "$out/expected"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# The reads and the BED files. Every read has a name of its own, but for the
# two reads of a pair, which differ in their flags. MD and NM are made up
# with the reads, so no reference is needed: a matching base is its own
# reference base.
python3 - "$work" "$out" <<'PYTHON'
import sys
work, out = sys.argv[1], sys.argv[2]
state = 20261219
def rand(n):
    """A number below n from a fixed sequence."""
    global state
    state = (state * 6364136223846793005 + 1442695040888963407) % (1 << 64)
    return (state >> 33) % n
def bases(n):
    return "".join("ACGT"[rand(4)] for _ in range(n))

SEQUENCES = [("chrA", 5_000_000), ("chrB", 1_200_000), ("chrC", 40_000), ("chrD", 300)]
LENGTH = dict(SEQUENCES)
reads = []  # (sequence index, position from 1, line)
serial = 0

def aligned(length):
    """A CIGAR string for a read of about this many aligned bases, its bases, MD, NM
    and the reference positions it covers."""
    kind = rand(20)
    ops = []
    if kind == 0:
        ops = [(rand(8) + 1, "S"), (length, "M")]
    elif kind == 1:
        ops = [(length, "M"), (rand(8) + 1, "S")]
    elif kind == 2:
        a = rand(length - 2) + 1
        ops = [(a, "M"), (rand(3) + 1, "I"), (length - a, "M")]
    elif kind == 3:
        a = rand(length - 2) + 1
        ops = [(a, "M"), (rand(12) + 1, "D"), (length - a, "M")]
    elif kind == 4:
        ops = [(rand(5) + 1, "H"), (length, "M")]
    else:
        ops = [(length, "M")]
    return ops

def record(sequence, position, ops, flag=None, mate=None, name=None):
    """Adds a read. `position` starts at 1."""
    global serial
    serial += 1
    name = name or f"r{serial:05}"
    if flag is None:
        flag = 16 * rand(2)
        chance = rand(100)
        if chance < 3:
            flag |= 1024
        elif chance < 5:
            flag |= 256
        elif chance < 6:
            flag |= 512
    sequence_bases, md, run, nm, span = "", "", 0, 0, 0
    for length, op in ops:
        if op in "M=X":
            for _ in range(length):
                base = "ACGT"[rand(4)]
                sequence_bases += base
                if rand(25) == 0:
                    other = "ACGT"[("ACGT".index(base) + 1 + rand(3)) % 4]
                    md += f"{run}{other}"
                    run = 0
                    nm += 1
                else:
                    run += 1
            span += length
        elif op in "IS":
            sequence_bases += bases(length)
            nm += length if op == "I" else 0
        elif op == "D":
            md += f"{run}^{bases(length)}"
            run = 0
            nm += length
            span += length
        elif op == "N":
            span += length
    md += str(run)
    cigar = "".join(f"{length}{op}" for length, op in ops)
    rnext, pnext, tlen = ("*", 0, 0) if mate is None else mate
    quality = "I" * len(sequence_bases)
    line = (f"{name}\t{flag}\t{SEQUENCES[sequence][0]}\t{position}\t{20 + rand(41)}\t{cigar}\t"
            f"{rnext}\t{pnext}\t{tlen}\t{sequence_bases}\t{quality}\tMD:Z:{md}\tNM:i:{nm}")
    reads.append((sequence, position, line))
    return span

def somewhere(sequence, low, high):
    length = 30 + rand(31)
    position = low + rand(max(1, high - low))
    position = max(1, min(position, LENGTH[SEQUENCES[sequence][0]] - 80))
    record(sequence, position, aligned(length))

# Spread over the sequences.
for _ in range(500):
    somewhere(0, 1, 5_000_000)
for _ in range(250):
    somewhere(1, 1, 1_200_000)
for _ in range(100):
    somewhere(2, 1, 40_000)
# Dense where the regions of edges.bed have their borders, so that reads end
# and begin at every position around them.
for _ in range(220):
    somewhere(0, 999_850, 1_000_120)
# Around the borders of the bins of an index: 16,384 and 131,072 positions.
for border in (16_384, 32_768, 131_072, 1_048_576, 2 * 1_048_576):
    for _ in range(16):
        somewhere(0, border - 70, border + 10)
    if border < 1_200_000:
        for _ in range(8):
            somewhere(1, border - 70, border + 10)
# Reads that skip over tens and hundreds of thousands of positions, which an
# index keeps in bins of their own.
for _ in range(30):
    position = 1 + rand(4_000_000)
    record(0, position, [(20 + rand(20), "M"), (30_000 + rand(600_000), "N"), (20 + rand(20), "M")])
for _ in range(10):
    position = 1 + rand(500_000)
    record(1, position, [(25, "M"), (20_000 + rand(300_000), "N"), (25, "M")])
# The first and the last positions of sequences.
record(0, 1, [(40, "M")])
record(1, 1, [(1, "M")])
record(2, 1, [(35, "M")])
record(0, 5_000_000 - 39, [(40, "M")])
record(2, 40_000, [(1, "M")])
# Pairs: both mapped; one of them unmapped and placed with its mate.
for _ in range(30):
    sequence = rand(3)
    limit = LENGTH[SEQUENCES[sequence][0]] - 500
    first = 1 + rand(limit)
    second = first + 60 + rand(200)
    name = f"pair{serial:05}"
    chrom = "="
    record(sequence, first, [(40, "M")], flag=1 | 2 | 32 | 64, mate=(chrom, second, second + 40 - first), name=name)
    record(sequence, second, [(40, "M")], flag=1 | 2 | 16 | 128, mate=(chrom, first, -(second + 40 - first)), name=name)
for _ in range(40):
    sequence = rand(3)
    position = 1 + rand(LENGTH[SEQUENCES[sequence][0]] - 100)
    name = f"half{serial:05}"
    record(sequence, position, [(40, "M")], flag=1 | 8 | 64, mate=("=", position, 0), name=name)
    serial += 1
    line = (f"{name}\t{1 | 4 | 128}\t{SEQUENCES[sequence][0]}\t{position}\t0\t*\t=\t{position}\t0\t"
            f"{bases(40)}\t{'I' * 40}")
    reads.append((sequence, position, line))
# On no sequence.
unplaced = []
for _ in range(50):
    serial += 1
    unplaced.append(f"u{serial:05}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases(40)}\t{'I' * 40}")

# Reads that end and reads that begin at the border of two bins of an index
# and one and two positions to either side of it: where a position more or
# less in what is looked up in an index loses a read. The sequence of numbers
# goes on afterwards from where it was, so the BED files do not depend on
# these reads.
kept = state
for sequence, borders in ((0, (16_384, 32_768, 131_072, 1_048_576)), (1, (16_384, 131_072))):
    for border in borders:
        for aside in (-2, -1, 0, 1, 2):
            record(sequence, border + aside - 29, [(30, "M")], flag=0)
            record(sequence, border + aside + 1, [(30, "M")], flag=16)
# Unmapped reads that have kept a CIGAR string, as some programs leave them:
# before the borders of regions of edges.bed, so that the positions of the
# CIGAR string reach into a region and the position of the read does not, and
# in the regions.
for start in range(999_915, 999_960, 3):
    record(0, start, [(40, "M")], flag=4)
for start in (16_350, 16_370, 16_384, 16_385):
    record(0, start, [(30, "M")], flag=4 | 16)
state = kept

order = sorted(range(len(reads)), key=lambda i: (reads[i][0], reads[i][1], i))
with open(f"{work}/reads.sam", "w") as sam:
    sam.write("@HD\tVN:1.6\tSO:coordinate\n")
    for name, length in SEQUENCES:
        sam.write(f"@SQ\tSN:{name}\tLN:{length}\n")
    sam.write("@CO\tGenerated reads on four reference sequences, for the tests of --references "
              "and --regions. Written by make_regions.sh.\n")
    for i in order:
        sam.write(reads[i][2] + "\n")
    for line in unplaced:
        sam.write(line + "\n")

def bed(name, lines):
    with open(f"{out}/{name}.bed", "w") as file:
        file.write("".join(line + "\n" for line in lines))

# Borders that reads end and begin at, two regions that touch, one inside
# another, a region of one position at the border of a bin, the first position
# of a sequence, a whole sequence, a sequence without reads, and a name that
# the header does not have.
bed("edges", [
    "# name, start from 0, end",
    "track name=edges",
    "chrA\t999950\t1000050\tfirst\t0\t+",
    "chrA\t1000050\t1000060",
    "chrA\t999990\t1000000",
    "chrA\t16383\t16384",
    "chrB\t0\t1",
    "chrC\t0\t40000",
    "chrD\t0\t300",
    "chrZ\t5\t500",
    "chrA\t3000000\t3000000",
])
# Three hundred regions of 1 to 2,000 positions, in no order.
scattered = []
for _ in range(300):
    name, length = SEQUENCES[rand(2)]
    start = rand(length - 2_000)
    scattered.append(f"{name}\t{start}\t{start + 1 + rand(2_000)}")
bed("scattered", scattered)
# Single positions, as the sites of a capture are.
sites = []
for _ in range(1_500):
    start = rand(5_000_000)
    sites.append(f"chrA\t{start}\t{start + 1}")
for _ in range(200):
    start = 999_800 + rand(400)
    sites.append(f"chrA\t{start}\t{start + 1}")
bed("sites", sorted(sites, key=lambda line: int(line.split("\t")[1])))
# Most of two sequences: more than an index saves anything on.
bed("wide", ["chrA\t100000\t4900000", "chrB\t0\t1200000"])
PYTHON

# The same reads as SAM (compressed, for its size), BAM and CRAM. The CRAM
# file is written without a reference, so that it keeps its MD tags and needs
# no FASTA file, and with a hundred reads to a container, to have many.
bgzip -c "$work/reads.sam" > "$out/reads.sam.gz"
samtools view --no-PG -b -o "$out/reads.bam" "$work/reads.sam"
samtools index -b "$out/reads.bam" "$out/reads.bam.bai"
samtools index -c "$out/reads.bam" "$out/reads.bam.csi"
samtools view --no-PG -C --output-fmt-option version=3.0 --output-fmt-option no_ref=1 \
    --output-fmt-option seqs_per_slice=100 -o "$out/reads.cram" "$work/reads.sam"
samtools index "$out/reads.cram" "$out/reads.cram.crai"
# And with four slices of sixty reads to a container, some of them with the
# reads of two sequences: an index names such a container once for every
# slice and every sequence.
samtools view --no-PG -C --output-fmt-option version=3.1 --output-fmt-option no_ref=1 \
    --output-fmt-option seqs_per_slice=60 --output-fmt-option slices_per_container=4 \
    --output-fmt-option multi_seq_per_slice=1 -o "$out/reads.slices.cram" "$work/reads.sam"
samtools index "$out/reads.slices.cram" "$out/reads.slices.cram.crai"
samtools view "$out/reads.slices.cram" | cmp - <(samtools view "$out/reads.cram")

# The BAM file once more, in many small blocks: a file of this size has two
# blocks otherwise, and an index that leads from block to block nowhere to
# lead. Fifteen reads at a time are written to a file of their own, and
# samtools cat puts the blocks of these files one after the other.
python3 - "$work" <<'PYTHON'
import sys
work = sys.argv[1]
lines = open(f"{work}/reads.sam").read().splitlines(keepends=True)
header = [line for line in lines if line.startswith("@")]
reads = [line for line in lines if not line.startswith("@")]
for piece, start in enumerate(range(0, len(reads), 15)):
    with open(f"{work}/piece{piece:04d}.sam", "w") as out:
        out.writelines(header + reads[start:start + 15])
PYTHON
for piece in "$work"/piece*.sam; do
    samtools view --no-PG -b -o "${piece%.sam}.bam" "$piece"
done
samtools cat --no-PG -o "$out/reads.blocks.bam" "$work"/piece*.bam
samtools index -b "$out/reads.blocks.bam" "$out/reads.blocks.bam.bai"
samtools index -c "$out/reads.blocks.bam" "$out/reads.blocks.bam.csi"
samtools view "$out/reads.blocks.bam" | cmp - <(samtools view "$out/reads.bam")

# The index of a BAM file with one reference sequence: it cannot be the index
# of the reads on four.
printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\nread\t0\tc\t10\t30\t4M\t*\t0\t0\tACGT\t*\n' \
    | samtools view --no-PG -b -o "$work/one.bam" -
samtools index -b "$work/one.bam" "$out/one_sequence.bai"

# What samtools takes: for every BED file with -L, reading the whole file,
# and the reads on two of the sequences by their names. Name and flags of
# each read, which together tell every record from every other.
for bed in edges scattered sites wide; do
    samtools view -L "$out/$bed.bed" "$out/reads.bam" | cut -f 1,2 > "$out/expected/$bed.txt"
    # Through the index it has to be the same reads.
    samtools view -M -L "$out/$bed.bed" "$out/reads.bam" | cut -f 1,2 | cmp - "$out/expected/$bed.txt"
done
samtools view -e 'rname=="chrB" || rname=="chrC"' "$out/reads.bam" | cut -f 1,2 \
    > "$out/expected/chrB_chrC.txt"
# Both together: the reads of edges.bed that are on chrA.
samtools view -L "$out/edges.bed" -e 'rname=="chrA"' "$out/reads.bam" | cut -f 1,2 \
    > "$out/expected/edges_on_chrA.txt"

# Reads at the very edges of one region, some of them without an alignment,
# unmapped reads that have a CIGAR string all the same, and reads around a
# region without a position: what counts as overlapping. samtools takes a
# mapped read without a CIGAR string for unmapped and says so; it chooses it
# by its position all the same.
cat > "$out/at_the_edge.sam" <<'SAM'
@HD	VN:1.6	SO:coordinate
@SQ	SN:c	LN:1000
@CO	Reads at the edges of the region c:100-200 of at_the_edge.bed (from 0, end not included), unmapped reads with a CIGAR string at its region c:325-335, and reads around its region without a position, c:400-400. Written by make_regions.sh.
skip_over	0	c	50	30	10M300N10M	*	0	0	ACGTACGTACGTACGTACGT	*	MD:Z:20	NM:i:0
deletion_reaches	0	c	81	30	10M10D5M	*	0	0	ACGTACGTACGTACG	*	MD:Z:10^ACGTACGTAC5	NM:i:10
insertion_does_not_reach	0	c	86	30	10M5I5M	*	0	0	ACGTACGTACGTACGTACGT	*	MD:Z:15	NM:i:5
ends_one_before	0	c	90	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
ends_at_the_start	0	c	91	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
only_clips_reach	0	c	91	30	10M20S	*	0	0	ACGTACGTACGTACGTACGTACGTACGTAC	*	MD:Z:10	NM:i:0
overlaps_by_one	0	c	92	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
no_cigar_inside	0	c	151	30	*	*	0	0	ACGTACGTAC	*
only_clips_inside	0	c	151	30	10S	*	0	0	ACGTACGTAC	*
unmapped_inside	4	c	151	0	*	*	0	0	ACGTACGTAC	*
starts_at_the_last	0	c	200	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
no_cigar_at_the_last	0	c	200	30	*	*	0	0	ACGTACGTAC	*
starts_one_after	0	c	201	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
no_cigar_one_after	0	c	201	30	*	*	0	0	ACGTACGTAC	*
unmapped_outside	4	c	301	0	*	*	0	0	ACGTACGTAC	*
unmapped_with_cigar_before	4	c	320	0	10M	*	0	0	ACGTACGTAC	*
unmapped_with_cigar_inside	4	c	330	0	10M	*	0	0	ACGTACGTAC	*
ends_before_the_place_between	0	c	391	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
spans_the_place_between	0	c	392	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
no_cigar_before_the_place_between	0	c	400	30	*	*	0	0	ACGTACGTAC	*
starts_after_the_place_between	0	c	401	30	10M	*	0	0	ACGTACGTAC	*	MD:Z:10	NM:i:0
nowhere	4	*	0	0	*	*	0	0	ACGT	*
SAM
printf 'c\t100\t200\nc\t325\t335\nc\t400\t400\n' > "$out/at_the_edge.bed"
samtools view -L "$out/at_the_edge.bed" "$out/at_the_edge.sam" 2> /dev/null | cut -f 1 \
    > "$out/expected/at_the_edge.txt"
