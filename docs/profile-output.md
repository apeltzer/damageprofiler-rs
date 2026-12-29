# Output of `damageprofiler-rs profile`

```sh
damageprofiler-rs profile -i sample.bam -o results/ [-r reference.fa] [--around 10] [--window 25] \
    [--library ds] [--treatment none] [--pairs fragments] [--mask-bed sites.bed] \
    [--by reference,library] [--min-reads-per-stratum 1] \
    [--references chrM,chr1 | --references-file names.txt] [--regions targets.bed] [--no-index] \
    [--subsample 0.1] [--seed 0] [--max-reads 1000000] [--threads 1] \
    [--exclude-flags 0xf04] [--require-flags FLAGS] [--min-mapq 0] [--only-merged] \
    [--min-length N] [--max-length N] [--min-baseq 0] \
    [--plot-positions 25] [--ymax 0.3] [--title TEXT] [--no-plots] [--no-report] \
    [--emit mapdamage-2.2.3,pmdtools-0.60]
```

writes eight files and `report.html` into the output directory and four plots into `plots/` below it, with `--emit mapdamage-2.2.3` four tables of mapDamage into `compat/mapdamage/`, five with `-r`, and with `--emit pmdtools-0.60` three files of PMDtools into `compat/pmdtools/`. This page says what is in them.

The input is SAM, BAM, CRAM 3.0 or 3.1, or SAM compressed with `bgzip`; which one is decided by content, not by the file name. `-i -` reads standard input. A CRAM file needs `-r` with the FASTA file it was written against ([CRAM input](#cram-input) below). With `-r`, the FASTA is compared with the header of the input first: a sequence of another length, or a FASTA with none of the header's sequences, ends the run. With `-r`, the reference bases of every read come from the FASTA, and the bases next to the reads are counted too ([below](#compositiontsv)). The layout of the tables is meant to stay. `--library` and `--treatment` say which of the counts are the damage of the library, and the damage is checked against them ([below](#the-kind-of-library)). The two reads of a pair that were not merged are counted as the two ends of their fragment ([below](#reads-of-pairs)). `--mask-bed` takes the reference bases at the positions of a BED file as `N` ([below](#masked-positions)). The summary file `damageprofiler-rs.json` has format version 1.8, which a published JSON Schema describes ([below](#damageprofiler-rsjson)).

## Which reads are counted

- Unmapped, secondary, supplementary, QC-fail and duplicate reads are left out, unless `--exclude-flags` says otherwise. More filters [below](#filters).
- With `-r`, the reference bases of a read come from the FASTA, also when it has an `MD` tag. A read whose tag gives other bases is counted with those of the FASTA, under `md_differs_from_reference` in the summary file, and a warning on standard error says how many there were: the tags may belong to another reference. A read on a sequence that the FASTA lacks, or one that runs past the end of its sequence there, takes its bases from its tag.
- Without `-r`, the reference bases come from the `MD` tags. A read whose tag does not fit its CIGAR or sequence is skipped; with `-r` it is counted.
- A read without usable `MD` tag that runs past the end of its reference sequence, or that is not placed on one, is skipped.
- A read without any `MD` tag when `-r` was not given ends the run with an error.

Skipped reads are counted in the summary file by reason, and the first ten are named on standard error.

## Reads of pairs

A read of a pair that was not merged is one end of a longer molecule: the first read starts at the fragment's 5' end, and the last read is the other strand read from the fragment's 3' end. Counting each as a molecule of its own, as DamageProfiler does, puts the 3' end of every read at a place that is no end of the molecule, where there is no damage, and counts the 3' damage of the fragment, which shows at the 5' end of the last read as `C>T`, as 5' damage.

`--pairs fragments`, the default, counts them as the ends of their fragment. A read is of a pair when it has the flag `paired` (`0x1`) and one of `first` (`0x40`) and `last` (`0x80`); a read with neither or both is counted as a molecule of its own.

| Read | Counted as |
| --- | --- |
| First read | The 5' end of the fragment, on the strand of the read; its 3' end is not counted |
| Last read | The 3' end of the fragment, on the strand opposite the read's: its bases and the reference's are complemented, its 5' end is counted as the fragment's 3' end, and its 3' end is not counted. With `-r`, the reference bases next to its 5' end are those next to the fragment's 3' end |
| Molecule length | The absolute template length (`TLEN`) of the first read, if the pair is proper (`0x2`) and it is not 0. The last read gives none, nor does a first read without one: they count in no length, and in everything else |

So a fragment of a proper pair counts as two reads in `strata.tsv`, both on the strand of the fragment, and as one molecule in `lengths.tsv`. Up to the length of each read, its end gives the counts that the whole fragment, read as one molecule, would give. The edit distances and identities are those of each read, of its own alignment.

The length filters `--min-length` and `--max-length` take the length of the fragment for both reads of a pair: they keep or leave out both. A read of a pair whose fragment has no length is left out by them under `length`.

`--pairs reads` counts each read as a molecule of its own, with both ends and its own length, as DamageProfiler 1.1 counts every read and as `profile` did before format 1.6. `legacy`, and the tables of mapDamage and PMDtools of `--emit`, count each read as their tools do, whatever `--pairs` says.

The summary file counts the first and the last reads of pairs that were counted as ends, in `reads.first_mates` and `reads.last_mates`, and the report shows them.

## Masked positions

`--mask-bed sites.bed` takes the reference bases at the positions of a BED file as `N`. A run with it counts what a run on the reference masked with `bedtools maskfasta` counts, with `MD` tags given again against the masked reference by `samtools calmd`. nf-core/eager masks a reference in this way so that the sites of a capture panel's SNPs, where a `C>T` can be the allele and not damage, are left out of PMDtools' damage. Here no new reference and no new `MD` tags are needed, and the same reads are counted with and without the mask.

The lines of the file are read as those of [`--regions`](#--regions-bed-reads-that-overlap-a-region), and regions that overlap or touch count as one. A masked base is a reference `N` wherever the reference bases are counted:

- In `counts.tsv` it is counted under the reference `N`, and so in no substitution of `frequencies.tsv`. A `C` or `G` next to it has the context `unknown`.
- With `-r`, the reference bases next to the molecules in `composition.tsv` are `N` where they are masked.
- The tables of mapDamage and PMDtools of `--emit` see an `N`, as their tools would see it in the masked reference.
- `md_differs_from_reference` compares the tags with the FASTA before the mask is applied, so a mask does not make the tags differ.

The edit distances and identities stay those of the alignment against the reference as it is: `samtools calmd` counts a read base that matched a masked base as a mismatch, but a mask says which sites to leave out of the damage, not how well a read fits. `reference_composition` describes the FASTA as it is, unmasked. No read is left out for lying on a masked position.

A line whose start and end are equal has no position and masks nothing. `bedtools maskfasta` masks the positions on both sides of such a line. A name that the input does not have masks nothing, and the run names it as for `--regions` ([names that the input does not have](#names-that-the-input-does-not-have)); if not one name is known, or the file has no region, the run ends with exit code 2.

The summary file gives the file, the number of regions after those that overlap or touch were joined, and the positions in them in `settings.mask`, and the reads with at least one masked reference base under their alignment, deleted bases included, in `reads.masked`; the report shows both. `legacy` has no mask.

With `--treatment full`, PMDtools takes the CpG context of a `C` from the next base of the read and not from the reference ([D-27](deviations.md#pmdtools-060)). Next to a masked position, the read can have the `G` that the masked reference does not: PMDtools counts that `C`, and `profile` does not. Where no masked position follows a `C` or comes before a `G` of the reference, `deamination.txt` is PMDtools' byte for byte (`tests/golden/pmdtools/library-masked-apart-cpg`).

## Filters

Seven options leave reads out, or single bases. They come after `--references`, `--regions` and `--subsample`: a read that one of those leaves out is not looked at. Every read a filter leaves out is counted in `reads.filtered` of the summary file under the first reason in this table that applies to it, and the counts are also on standard error and in the report.

| Option | Leaves out | Reason in `reads.filtered` |
| --- | --- | --- |
| `--exclude-flags FLAGS` | Reads with any of the flags. Unless given: `unmapped,secondary,supplementary,qc_fail,duplicate`, which is `0xf04` | The read's first flag in the order of the flags below |
| `--require-flags FLAGS` | Reads without all of the flags | `without_required_flags` |
| `--min-mapq Q` | Reads whose mapping quality is below `Q`. A read whose mapping quality is not available, 255, is kept, as by `samtools view -q` | `mapping_quality` |
| `--only-merged` | Reads that were not merged from a pair: those whose names begin with neither `M_` nor `MT_`, the prefixes that AdapterRemoval 2 gives merged reads and merged reads trimmed afterwards | `not_merged` |
| `--min-length N`, `--max-length N` | Molecules shorter or longer than `N`, by the length of `lengths.tsv`: clipped bases included; for both reads of a pair the length of their fragment, and a read of a pair whose fragment has none ([reads of pairs](#reads-of-pairs)) | `length` |
| `--min-baseq Q` | Read bases below quality `Q` ([below](#base-qualities)), and reads without base qualities | `no_base_qualities` |

**Flags** are given as samtools takes them: a number, decimal (`3844`) or hexadecimal (`0xf04`), or names separated by commas, those of the summary file or those of samtools, in any case (`secondary,DUP`).

| Bit | Name | samtools |
| --- | --- | --- |
| `0x4` | `unmapped` | `UNMAP` |
| `0x100` | `secondary` | `SECONDARY` |
| `0x800` | `supplementary` | `SUPPLEMENTARY` |
| `0x200` | `qc_fail` | `QCFAIL` |
| `0x400` | `duplicate` | `DUP` |
| `0x1` | `paired` | `PAIRED` |
| `0x2` | `proper_pair` | `PROPER_PAIR` |
| `0x8` | `mate_unmapped` | `MUNMAP` |
| `0x10` | `reverse` | `REVERSE` |
| `0x20` | `mate_reverse` | `MREVERSE` |
| `0x40` | `first` | `READ1` |
| `0x80` | `last` | `READ2` |

`--exclude-flags` replaces the five of the default, as `samtools view -F` does: `--exclude-flags 0x4` counts duplicates, secondary and supplementary alignments too. Unmapped reads have no alignment to count and are left out whatever the set, which is why `--exclude-flags ""` leaves out only those. A decimal number with a leading zero, which samtools would read as octal, is refused, and so is a bit above `0x800`.

A filter that no read can pass is a usage error, exit code 1, before anything is read: `--require-flags unmapped`; a flag both required and left out, such as `--require-flags secondary` with the default of `--exclude-flags`; and `--min-length` above `--max-length`.

### Base qualities

With `--min-baseq Q`, a read base of a quality below `Q` is not counted, and neither is the reference base it is aligned to. The pair is in neither `counts.tsv` nor `frequencies.tsv`, and the read base is not in `composition.tsv`. mapDamage 2 treats bases below its `--min-basequal` in the same way. An inserted base is a read base like any other; a deleted base has no quality and is counted as before.

The read is still counted, with its other bases, its length and its edit distance, and the positions of its bases stay what they were. A read without base qualities (`*`) cannot be checked, so with `--min-baseq` it is left out, where mapDamage would count all its bases and warn. `Q` is at most 93, the highest quality that SAM can hold; 0 counts every base, as without the option.

### With the other options

`--max-reads N` stops after `N` reads that passed the filters, and `--by` groups the reads that passed. The output does not depend on `--threads`. On a BAM file of 2.9 million records on one chromosome, one thread took as long as before filters existed, and 3 % longer with `--min-mapq 25 --min-length 30 --min-baseq 20`.

## Positions

Positions are counted on the sequenced molecule, from each of its ends, and start at 1: position 1 at the 5' end is the first base of the molecule, position 1 at the 3' end its last. A reverse-strand read is turned around first, so its 5' end is the last base of the stored sequence, and its bases and the reference bases under them are complemented.

Soft-clipped and hard-clipped bases belong to the molecule. They shift the positions of the bases after them and count towards the length, but they appear in no table.

A deleted reference base has no base in the read. Seen from the 5' end it has the position of the read base that follows it, seen from the 3' end that of the read base before it.

`--window` sets how many positions from each end are in the tables: 25 unless given.

`--threads`, or `-@`, sets how many threads work: 1 unless given. The files are the same, byte for byte, for any number, and so are the messages and the exit code.

## Groups of reads

`--by` counts the reads per group as well as all together, in the same pass. It takes one or more of these keys, separated by commas:

| Key | Reads are grouped by |
| --- | --- |
| `reference` | The reference sequence they are aligned to |
| `sample` | The sample of their read group, `SM` in the `@RG` line |
| `library` | The library of their read group, `LB` |
| `read-group` | Their read group, the `RG` tag |

With several keys there is a group for every combination that has a read: `--by reference,library` gives each library on each reference sequence its own group. A group is called a stratum in the files.

**Names.** A stratum is named by its values in the order of the keys, joined by `;`, such as `chr1;lib2`. `all` is every counted read and comes first in every file. A value that is not known is `*`: the reference sequence of a read that is placed on none, and sample, library or read group of a read without `RG` tag, with an `RG` tag that the header does not have, or whose `@RG` line lacks the field. In a value, `%`, `;`, tab, line feed and other control characters are written as `%` and two hexadecimal digits (`%25`, `%3B`), and so is a byte that is not UTF-8. A value that is exactly `*` is written `%2A`, and a stratum whose whole name would be `all` is written `%61ll`.

**Order.** The strata come in the order of the header: reference sequences as the `@SQ` lines have them, the values of the other keys together by the first `@RG` line that has that combination, and `*` last. The reference sequence decides first if `reference` is the first key; otherwise it decides last.

**Small groups.** `--min-reads-per-stratum N` leaves groups with fewer than `N` counted reads out of the tables and the summary file. They are still counted, still part of `all`, and still listed in `strata.tsv`. `N` is 1 unless given, so every group is written. A group takes about 12 kB in the tables at a window of 25, which is 12 GB for a reference with a million sequences that all have reads; a larger `N` is the way to keep that down.

**Memory.** At a window of 25, a group takes 1 to 5 kB while it has up to a few hundred reads, about 15 kB from then on, and about 50 kB once one of its counts has passed 65,535. The two larger figures are four times that at a window of 100. A group has to be counted before its size is known, so `--min-reads-per-stratum` does not change this. The measurements are in [decisions/0003-strata.md](decisions/0003-strata.md).

The groups do not depend on `--threads`.

## Reads of some places

Three options count only the reads at some places of the reference. With one of them, the reads elsewhere are as if they were not in the input: they are in no table, in no group, and in no number of the summary file.

### `--references NAMES` and `--references-file FILE`: whole sequences

`--references chrM` counts the reads on the reference sequence `chrM`, and `--references chr1,chr2,chrM` those on any of the three. `--references-file names.txt` takes the names from a file, one on a line, which is the way for a name with a comma in it. Unmapped reads that are placed on a sequence with their mates belong to it; they are left out afterwards for being unmapped, as always.

### `--regions BED`: reads that overlap a region

`--regions targets.bed` counts the reads that overlap a region of the BED file. A line of it is the name of a sequence, the first position counted from 0, and the position after the last, separated by tabs or blanks; further columns are not read, and lines that are empty or begin with `#`, `track` or `browser` are passed over.

A read overlaps a region if its alignment and the region share at least one position of the reference. These are the reads that `samtools view -L targets.bed` gives:

- Deleted and skipped positions (`D` and `N` in the CIGAR string) belong to the alignment. Clipped and inserted bases do not.
- A read is counted whole, also the part of it that lies outside the region. `--regions` chooses reads; it does not cut them.
- A read that ends at the position before a region, or begins at the position after it, does not overlap it.
- An unmapped read that is placed with its mate is at the one position it is placed at, also when it has kept a CIGAR string. A mapped read without a CIGAR string likewise.
- A line whose start and end are equal is the place between two positions. Reads whose alignment covers the position before it and the one after it overlap it.
- Regions that overlap or touch count as one. The summary file gives their number and the positions in them.

With both `--references` and `--regions`, a read has to be on one of the named sequences and overlap a region.

### Names that the input does not have

A name that is not a reference sequence of the input chooses nothing. The run says how many such names there are and shows the first ten. If not one name of a list is known, or a list is empty, the run ends with exit code 2: the usual reason is a list for another reference, `1` where the input has `chr1`.

### The index

A BAM or CRAM file with an index next to it is not read whole: the index says which parts of the file can hold reads of the places, and only these are read. For `reads.bam` the index is the first of `reads.bam.csi`, `reads.csi`, `reads.bam.bai` and `reads.bai` that exists; for `reads.cram` it is `reads.cram.crai` or `reads.crai`. Standard input and SAM text are read whole.

The files are the same with an index and without one, byte for byte. The index only saves time, and the run says on standard error when it was used. Three things follow from reading less:

- A record that cannot be read in a part that is left out is not noticed, where reading the whole file would end with an error.
- The number of a record in an error message counts the records that were read, not the records of the file. The message says so.
- An index is taken at its word. An index of another file, or of the file as it was before it was changed, leads to the wrong places, and reads are missed without a sign of it. If the index is older than the input the run warns and uses it, as samtools does for a BAM file. An index that cannot be read, or that names more reference sequences or bytes than the input has, is not used; the run says so and reads the whole file.

`--no-index` reads the whole file whatever lies next to it.

How much an index saves depends on how the places are spread. An index of a BAM file knows the file by stretches of 16,384 positions, and one of a CRAM file by slices of some thousands of reads, so a region costs at least the reading of such a stretch or slice. On a BAM file of 2.9 million records on one chromosome, one thread took 0.07 s with the index for a region of a million positions and 0.96 s without, 0.49 s and 0.94 s for 2,000 regions of 120 positions spread over the chromosome, and 1.05 s either way for 25,000 single positions, which touch every stretch. A sequence without reads took 0.003 s and 0.88 s. With sixteen threads only places that are megabytes of the file apart are had sooner: 0.02 s for the one region, against 0.22 s for the whole file and for the spread regions. The same from CRAM, where the 2,000 regions already touch every slice, and the rest are in the [decision record](decisions/0006-places.md).

## Fewer reads

Two options count fewer reads than the input has. Neither changes how a read is counted, and both can be given together.

### `--subsample FRACTION`: a random share

`--subsample 0.1` counts about one read in ten. The fraction is above 0 and at most 1.

Whether a record belongs to the share depends on its read name and on `--seed`, and on nothing else:

- The same reads are chosen for any number of threads, from SAM, BAM and CRAM, in any order of the records, on any machine, and in the next run. `--seed` is 0 unless given; another seed chooses other reads.
- Records with the same name are chosen together: the two reads of a pair, and the secondary and supplementary alignments of a read.
- With one seed, the reads of a smaller fraction are among those of a larger one.
- The share is the fraction on average, not exactly, because every name is a draw of its own. Of a million reads, `0.1` gives 100,000 give or take a few hundred.
- Records without a name (`*`) are all chosen or all left out, and so are reads from different libraries that happen to have the same name.

A record outside the share is not decoded. It is one of `reads.records` and of `reads.not_sampled` and is in no other number, whatever its flags, and an error in it is not found.

The rule, for anyone who wants to choose the same reads elsewhere: the name is hashed with SipHash-2-4 under the key (seed, 0), and the record is kept if the upper 53 bits of the hash, as a number, are below the fraction times 2^53.

### `--max-reads N`: the first reads

`--max-reads N` stops when `N` reads have been counted. The rest of the input is not read. Reads that are left out for a flag, skipped, or outside the share of `--subsample` do not count towards `N`.

The output is that of an input which ends with the read that made `N`: the files, the messages and the exit code, for any number of threads. `reads.records` is the number of records up to that read, and an error behind it is not found. The summary file says in `reads.stopped_at_max_reads` whether the run stopped this way; whether the input had more reads is then not known.

These are the first reads of the input, not a random choice. In a file sorted by coordinate they are the reads at the start of the first reference sequences, and with `--by reference` only those sequences get a group. For reads from all over the file, use `--subsample`. Both together count the first `N` of the share.

When the input is standard input and the run stops this way, nothing is said about whether the stream ended as a complete file does: its end was not read.

### What they save

A share saves the decoding and counting of the other records, not the reading of the file. A stop saves everything behind it. On a BAM file of 2.9 million records, one thread took 4.0 s for all reads, 2.5 s for `--subsample 0.5`, 1.2 s for `--subsample 0.1` and 0.14 s for `--max-reads 100000`; with sixteen threads 0.34 s, 0.22 s, 0.22 s and 0.02 s ([decision record](decisions/0004-sampling.md)).

## CRAM input

CRAM 3.0 and 3.1 are read, by `profile` and by `legacy`, from a file or from standard input. A file of another version ends the run with exit code 3; `samtools view -C --output-fmt-option version=3.1` writes one that is read.

**The reference.** A CRAM file stores most reads as what differs from the reference, so `-r` has to name the FASTA file that the reads were mapped to. It is not looked for anywhere else: not through `REF_PATH` or `REF_CACHE`, not at the path in the header, not on a server. What can go wrong is told apart:

| Message | Meaning |
| --- | --- |
| "… and no reference was given" | `-r` is missing |
| "… the reference sequence `NAME`, which the reference that was given does not have" | The FASTA file lacks a sequence that reads are on. A FASTA file with only some of the sequences is enough for SAM and BAM with `MD` tags, not for CRAM |
| "… is not the one the CRAM file was written with: the bases of `NAME` from position … to … do not have the checksum in the file" | The FASTA file has other bases there than the one the file was written with |

All three are exit code 2. Lowercase letters in the FASTA file do not matter.

**Mismatches are counted against the reference**, as for a BAM file without `MD` tags: a CRAM file has no `MD` tags unless it was written to keep them (`store_md` of samtools), and then they are used. The numbers are those of the BAM file with the same reads.

**A file with its reference inside** (`embed_ref`) still needs `-r`, because its reads have no `MD` tags to count with. **A file written without a reference** (`no_ref`) keeps its tags and is counted without `-r`.

**Threads and memory.** A CRAM file is made of containers of some thousands of reads, and a container is unpacked as a whole, by the thread that counts its reads. Each thread holds one container at a time, so memory grows with the number of threads and with the size of the containers. With the 10,000 reads per container that samtools writes unless told otherwise, 2.9 million reads of a human chromosome took 157 MiB on one thread and 452 MiB on sixteen, the chromosome included; with the 100,000 of the `archive` profile, 2.3 GiB on sixteen. Fewer threads is the way to less. The same reads took a quarter longer to count from CRAM 3.1 than from BAM, and three times as long again from an `archive` file ([decision record](decisions/0005-cram.md)).

**Files of other programs.** Besides files of samtools, files of Picard, of scramble (io_lib) and of cramtools are among the tests. Two kinds deserve a word:

- Picard 2.18.9 and cramtools 3.0 count the positions in a slice with reads of several sequences from −1, where the specification has 0. samtools 1.16.1 and 1.25 refuse such files. They are read here, with the reads where samtools 1.10 has them.
- A file written without read names, or without those of pairs (`scramble -n`), gives its reads made-up names. `--subsample` chooses by name and so chooses other reads from it than from the file it was made from.

An index of the CRAM file (`.crai`) is not used.

## Symbols

`A`, `C`, `G`, `T`; `N` for anything else, which includes ambiguity codes; `-` for no base: as reference symbol under an inserted base, as read symbol over a deleted one. Lowercase letters of the reference are read as uppercase.

## The tables

All tables are tab-separated with one header line. The first column of each is `stratum`: `all`, and after its rows those of each group, if `--by` was given. The columns below follow it.

### `strata.tsv`

One row for `all` and one for every group, also for those that `--min-reads-per-stratum` keeps out of the other tables.

| Column | Content |
| --- | --- |
| `stratum` | The name of the stratum |
| One column per key: `reference`, `sample`, `library`, `read_group` | The value of the group for that key, written as in the name. `all` in the row of `all` |
| `reads` | Counted reads |
| `reads_forward`, `reads_reverse` | Of these, on the forward and on the reverse strand; a read of a pair on the strand of its fragment |
| `mean_edit_distance` | The mean of the edit distances of [`edit_distance.tsv`](#edit_distancetsv); `NA` without reads |
| `mean_identity` | The mean of the identities of [`identity.tsv`](#identitytsv), in percent, so of identities rounded down to tenths; `NA` without a read that has one |

Without `--by` the file has the row of `all` and no key columns.

### `counts.tsv`

One row for every combination that was seen at least once.

| Column | Content |
| --- | --- |
| `end` | `5p` or `3p` |
| `strand` | `+` or `-`, the strand of the read |
| `position` | Position from that end, from 1 |
| `reference` | Reference symbol |
| `read` | Read symbol |
| `context` | For a reference `C` or `G`: `CpG`, `nonCpG`, or `unknown` when the neighbouring reference base is not known. `.` for every other reference symbol |
| `count` | Number of times |

A `C` is in CpG context when the next reference base is `G`, a `G` when the one before is `C`, on the forward strand of the reference. An `MD` tag says nothing about the bases next to an alignment, so without `-r` a `C` or `G` at its edge is `unknown`. With `-r` they are read from the FASTA, also for reads with tags. At the ends of a reference sequence, next to a skipped region and next to a base other than `A`, `C`, `G` and `T`, the context is `unknown` in any case.

### `frequencies.tsv`

One row per end and position, both strands together.

| Column | Content |
| --- | --- |
| `end`, `position` | As in `counts.tsv` |
| `A`, `C`, `G`, `T` | How often this reference base was under an `A`, `C`, `G` or `T` of the read |
| `A>C`, `A>G`, `A>T`, `C>A`, `C>G`, `C>T`, `G>A`, `G>C`, `G>T`, `T>A`, `T>C`, `T>G` | The share of that reference base which the read shows as the other base: the count of the pair divided by the column of the reference base. `NA` where that column is 0 |

`C>T` at the 5' end and `G>A` at the 3' end are the damage curves of a double-stranded library. For reads without clipped bases, insertions and deletions they are the numbers of DamageProfiler's `5pCtoT_freq.txt` and `3pGtoA_freq.txt`.

### `lengths.tsv`

`strand`, `length`, `count`: the number of molecules per strand and length, clipped bases included: of each read, and of each fragment of a pair, by the template length of its first read ([reads of pairs](#reads-of-pairs)).

### `edit_distance.tsv`

`edit_distance`, `count`: the number of reads per edit distance, which is mismatches plus inserted plus deleted bases. Only two equal bases out of `A`, `C`, `G`, `T` are a match. Clipped bases do not count.

This is the `NM` tag that `samtools calmd` writes, with one difference: samtools 1.25 takes two equal ambiguity codes other than `N`, such as `R` in the read over `R` in the reference, as a match, and this tool as a mismatch. `N` over `N` is a mismatch in both. The tag of the aligner is not read, so a file without `NM` tags or with those of another reference gives the same numbers.

### `identity.tsv`

`identity`, `count`: the number of reads per identity in percent, smallest first. The identity of a read is the share of its alignment columns that match: of its aligned, inserted and deleted bases, those that the edit distance does not count, which is 100 % times (1 − edit distance / columns). BLAST counts identity so. Clipped bases and skipped regions are not columns.

- **Rounded down to tenths**, with one decimal: 100.0 is a read without differences, and a read of 1,000 columns with one mismatch has 99.9, not 100.0. A read of 40 bases with one mismatch has 97.5.
- **A read without columns has no identity** and is not in the table, so its counts can add up to fewer reads than `edit_distance.tsv`.
- **Inserted and deleted bases count once each**, as they do in the edit distance. An identity that counts a gap of several bases once (gap-compressed) can be computed from the CIGAR and `NM` tag, not from this table.

### `composition.tsv`

One row per group, `end`, `strand` and `position` with the number of read bases `A`, `C`, `G`, `T` and `N` there. Inserted bases are in it; clipped bases and deletions are not.

With `-r`, rows with negative positions come before them, with the bases of the reference next to the molecule: at the 5' end, -1 is the reference base just before the molecule's first base, -2 the one before that; at the 3' end, -1 is the base just after its last base. They are taken on the strand of the molecule, so for a reverse-strand read they are complemented and the 5' side is the right one on the reference. `N` counts every base of the FASTA other than `A`, `C`, `G` and `T`, in either case. `--around N` sets how many positions, 10 unless given and at most 1,000; `--around 0` leaves the rows out, and so does a run without `-r`, where `--around` above 0 is an error on the command line.

- The bases come from the FASTA for every read, also for reads with `MD` tags, which do not hold them.
- An end of a molecule that is clipped, by a soft or a hard clip, gets no rows: the reference next to the alignment is not next to the molecule there.
- Near either end of a reference sequence a read gets fewer bases, and none past it.

The bases of the reference sequences that the reads are on are in the summary file, as `reference_composition`, to compare the rows with: each sequence that has a counted read, counted once.

**Reading the reference.** Input sorted by position asks for one reference sequence after the other, and each is read whole from the FASTA once. When a read is on a sequence that comes before the previous read's sequence in the header, the input is not sorted, and from then on only the bases around each read are read, so that memory stays that of one sequence; the bases of the sequences that were not read whole are counted at the end. The output is the same either way. On a BAM file of 2.9 million reads of 100 bases with `MD` tags on one chromosome of 63 million bases, one thread took 2.01 s with `-r`, 1.94 s with `-r --around 0` and 1.84 s without `-r`; with `-r` the run held 67 MiB, the chromosome included, and 6 MiB without. `--emit pmdtools-0.60` took 2.41 s with `-r`.

## The kind of library

`--library` and `--treatment` say how the library was built, and so which of the counts show its damage. They change no table and no plot, which hold every substitution at every position, in CpG context and outside it (`counts.tsv`). They change `strata[].deamination` in the summary file and the numbers that the report shows first.

| Option | Library | Damage |
| --- | --- | --- |
| `--library ds` | Double-stranded, unless given | `C>T` at the 5' end, `G>A` at the 3' end |
| `--library ss` | Single-stranded | `C>T` at both ends |
| `--treatment none` | Not treated with uracil-DNA glycosylase (UDG), unless given | Of every reference `C`, or `G` for `G>A` |
| `--treatment half` | UDG-half | Of those in CpG context, and at position 1 of each end of those in any context |
| `--treatment full` | Full UDG | Of those in CpG context |

UDG removes the uracil that deamination leaves, but not the thymine that a methylated cytosine becomes, and cytosines are methylated mostly in CpG context. A double-stranded library shows the damage of the 3' end on the strand that was filled in opposite it, as `G>A`.

The frequency is counted as in `frequencies.tsv`, both strands together: of the reference bases counted, the share that the read shows damaged, among those under an `A`, `C`, `G` or `T` of the read. These are the rules of PMDtools 0.60 for `--deamination`, `--UDGhalf` and `--CpG`, without two slips of its own ([D-27 and D-28](deviations.md#pmdtools-060)). PMDtools has no table for the 3' end of a single-stranded library; the same contexts are taken there.

- **A base whose context is not known is not counted** where only CpG context counts. That is a `C` or `G` at the edge of an alignment whose neighbour outside it is not known ([`counts.tsv`](#countstsv)). The `C` at the 5' end and the `G` at the 3' end have their partner inside the read, so a double-stranded library loses nothing by it. The `C` at the 3' end of a single-stranded molecule has its partner outside, so `--library ss --treatment full` needs `-r` for a number at position 1 of the 3' end.
- **Every group of `--by` has the kind of the run.** Libraries of one sample that were built or treated differently need a run each.
- **The tables of mapDamage do not change.** Its own `--single-stranded` changes only its Bayesian estimates, which this tool does not write yet.

### The kind the damage shows

The kind of library is never taken from the reads. After counting, `profile` checks it: from the counts of all reads and of each group in the tables it calls the strandedness and the treatment that the damage shows, and compares them with `--library` and `--treatment`. The rules and cutoffs are those of the mode check of pmdshodh 0.4.2, which set them on real libraries: double- and single-stranded, untreated, UDG-half and full UDG, and modern DNA, which gives no call. The call changes nothing that is counted.

| Sites, both strands together | Used for |
| --- | --- |
| `C>T` at the last base, in any context, and `G>A` there | Strandedness |
| At a CpG that ends the molecule: `C>T` at its `C`, the second base from the 3' end, and `G>A` at its `G`, the last base | Strandedness, where the last base makes no call |
| `C>T` outside CpG context at the first base, at the second, and at bases 21 to 25 together, the background | Treatment |
| `C>T` in CpG context at the first base | Full UDG |

- **Strandedness.** Single-stranded where the 3' end shows `C>T` more than `G>A`, double-stranded in the mirror case: the larger rate at least 0.005 above the smaller, at least twice as high, and with a two-proportion z statistic of at least 5. The last base in any context decides when it calls; otherwise the CpG at the end. Opposite calls give none.
- **Treatment.** With the first base at least 0.04 above the background, the excess of the second base over the background is compared with that of the first: below 0.15 times is UDG-half, above 0.35 times untreated, in between no call. With less damage at the first base, full UDG where its excess is below 0.02 and `C>T` in CpG context at the first base lies above that outside by 0.02 at least, at least three times as high, with a z of at least 5. Little damage alone is not full UDG.
- **No call** without 500 sites behind every rate a call uses, or without a clear pattern. The background needs all of bases 21 to 25: with a `--window` of fewer than 25 positions the treatment is not called.
- **Where it shows.** A call that disagrees with the options gives a note on standard error, which says what the reads show, and one more that names the groups of the tables, the first ten, whose damage disagrees:

  ```
    note: at the 3′ end the reads show C>T (29.7 %) more often than G>A (0.2 %), as single-stranded libraries do; they were counted as --library ds
    note: outside CpG context the reads show C>T at 30.5 % of the first 5′ bases but at 0.0 % of the second, as after UDG-half treatment; they were counted as --treatment none
  ```

  The summary file has the calls and the sites of all reads and of every group in `strata[].pattern`, and the report a line under the numbers of each.
- **Counted with the tables.** The sites are sums of `counts.tsv`: of the reads that the filters keep, the reads of pairs as ends of their fragments, with `--min-baseq` and `--mask-bed`. pmdshodh counts them in a pass of its own, which differs for reads shorter than 35 bases and for a `C` before a deletion ([D-36 and D-37](deviations.md#pmdshodh-042)).
- **Mixed libraries.** A file with libraries of several kinds can show no clear pattern for all reads; `--by library` or `--by read-group` checks each.

## `damageprofiler-rs.json`

What was run, what happened to the reads, and for all reads and each group a summary and the numbers of `counts.tsv`, `lengths.tsv`, `edit_distance.tsv`, `identity.tsv` and `composition.tsv`. A program that reads this file needs no table.

| Key | Content |
| --- | --- |
| `tool_name`, `tool_version`, `format_version` | `damageprofiler-rs`, its version, and the version of this layout |
| `input`, `reference` | The files as they were named on the command line; `reference` is `null` without `-r` |
| `settings` | `command`, `positions` (`native`), `window`, `around` (the reference bases counted next to each end; 0 without `-r`), `library` (`ds` or `ss`) and `treatment` (`none`, `half` or `full`) ([the kind of library](#the-kind-of-library)), `pairs` (`fragments` or `reads`, [reads of pairs](#reads-of-pairs)), `excluded_flags` and `required_flags` (lists of the names of the [flags](#filters), `unmapped` always among the excluded), `min_mapping_quality` and `min_base_quality` (0 unless given), `only_merged`, `min_length` and `max_length` (`null` unless given), `by` (the keys as a list, `read_group` with an underscore; empty without `--by`), `min_reads_per_stratum`, `subsample` (the fraction) and `seed` (both `null` without `--subsample`), `max_reads` (`null` without `--max-reads`), `references` (the names given with `--references` or `--references-file` that the input has, in the order of its header; `null` without them), `regions` (`file`, the number of `regions` after those that overlap or touch were joined, and the `positions` in them; `null` without `--regions`), `mask` (the same for `--mask-bed`; `null` without it, [masked positions](#masked-positions)) |
| `reads.records` | Records of the input: all of them, unless the run stopped at `--max-reads`. With `--references` or `--regions`, the records at the chosen places |
| `reads.stopped_at_max_reads` | `true` if the run stopped because `--max-reads` reads were counted, `false` otherwise |
| `reads.not_sampled` | Records outside the share of `--subsample`; 0 without it |
| `reads.used` | Reads that were counted |
| `reads.filtered` | Reads left out, by reason: each of the twelve flags, `without_required_flags`, `mapping_quality`, `not_merged`, `length` and `no_base_qualities`, all of them always there. A read is counted under the first reason that applies, in this order ([filters](#filters)) |
| `reads.skipped` | Reads skipped, by reason: `md_unusable`, `past_reference_end`, `unplaced` |
| `reads.md_replaced_by_reference` | Reads with an unusable `MD` tag whose bases came from the reference |
| `reads.md_differs_from_reference` | Reads with a usable `MD` tag that gives other reference bases than the FASTA, whose bases came from the FASTA; 0 without `-r` |
| `reads.first_mates`, `reads.last_mates` | Of the reads used, the first and the last reads of pairs, counted as the 5' and the 3' end of their fragment; 0 with `--pairs reads` |
| `reads.masked` | Of the reads used, those with at least one masked reference base under their alignment, deleted bases included; 0 without `--mask-bed` |
| `reference_composition` | `sequences`, the number of reference sequences with a counted read, and how many of their bases are `A`, `C`, `G` and `T`, in either case, and `N`, every other base. `null` without `-r` or with `--around 0` |
| `strata_counted` | Number of groups that were counted, `all` not among them; 0 without `--by`. It can be larger than the number of entries in `strata`, which leaves out groups below `--min-reads-per-stratum` |
| `strata[].name`, `reads`, `reads_forward`, `reads_reverse` | `all` first, then every group that is in the tables, with its reads, a read of a pair on the strand of its fragment |
| `strata[].keys` | For a group, its value for each key, written as in the name. `all` has no such entry |
| `strata[].length` | `mean`, `median`, `std_dev` (with n − 1 in the denominator; 0 for one read), `min`, `max` of the molecule lengths; `null` without a molecule of known length |
| `strata[].damage` | For `5p` and `3p`, the curves `C>T` and `G>A` of `frequencies.tsv` as arrays, position 1 first; `null` where the table has `NA` |
| `strata[].deamination` | The damage of the [kind of library](#the-kind-of-library) at each end: for `5p` and `3p`, the `substitution`, `C>T`, or `G>A` at the 3' end of a double-stranded library, and its `frequencies`, position 1 first; `null` where no reference base of it was counted. Without `--treatment` the same numbers as in `damage` |
| `strata[].pattern` | The [kind the damage shows](#the-kind-the-damage-shows): `library` with `seen` (`ds`, `ss` or `null` without a call), `agrees` (whether it is `settings.library`; `null` without a call) and `by_cpg` (whether the CpG at the 3' end made the call); `treatment` with `seen` (`none`, `half`, `full` or `null`) and `agrees`; `sites`, the eight numbers of sites behind the calls, each with `sites`, `changed` and `rate` (`null` without sites): `5p_first_c_to_t`, `5p_second_c_to_t`, `5p_background_c_to_t` and `5p_first_cpg_c_to_t`, `3p_last_c_to_t`, `3p_last_g_to_a`, `3p_cpg_c_to_t` and `3p_cpg_g_to_a` |
| `strata[].lengths` | `lengths.tsv`: for the strands `+` and `-`, `[length, count]` pairs, shortest first. As many as the reads on the strand, unless reads of pairs were counted as ends: then fewer, without the last reads and the first reads whose fragment has no length |
| `strata[].edit_distance` | `edit_distance.tsv`: `[edit distance, count]` pairs, smallest first |
| `strata[].edit_distance_stats` | `mean`, `median`, `std_dev`, `min` and `max` of the edit distances, as for `length`; `null` without reads |
| `strata[].identity` | `identity.tsv`: `[identity, count]` pairs, the identity in percent with one decimal, smallest first |
| `strata[].identity_stats` | `mean`, `median`, `std_dev`, `min` and `max` of the identities in percent, rounded down to tenths; `null` without a read that has one |
| `strata[].counts` | `counts.tsv`: one entry for every `end`, `strand`, `reference`, `read` and `context` that was seen at a position of the window, with `counts`, its count at each position, position 1 first. The entries are ordered by end, strand, reference, read and context, as the rows of the table are at each position |
| `strata[].composition` | `composition.tsv`: for `5p` and `3p` and the strands `+` and `-`, the number of each read base `A`, `C`, `G`, `T` and `N` at each position |
| `strata[].flanks` | The rows of `composition.tsv` with negative positions, in the same form: the number of each reference base at each distance, the base next to the end first, `around` numbers in each list |

The other frequencies of `frequencies.tsv` follow from `counts`: the count of a pair, both strands and all contexts together, divided by how often the reference base was under an `A`, `C`, `G` or `T` of the read. A group too small for the tables, which `strata.tsv` lists, is not in the file.

**Schema.** The JSON Schema [`schema/damageprofiler-rs-1.8.schema.json`](../schema/damageprofiler-rs-1.8.schema.json) (draft 2020-12) describes the file. Its identifier is its address, https://raw.githubusercontent.com/apeltzer/damageprofiler-rs/main/schema/damageprofiler-rs-1.8.schema.json. The schema refuses every key that it does not describe. [Every key on one page](json/summary.md).

**Versions.** `format_version` says which layout a file has. A key added, or a name added to those that a list can hold, raises the second number, and a program written for the first can pass over keys and names it does not know. Anything else, a key removed or renamed or a value that means something else, raises the first. The schema of every version stays in `schema/`: a file of 1.4 does not fit the schema of 1.3, which refuses its new key.

| Version | Changes |
| --- | --- |
| 1.0 | The first |
| 1.1 | The settings of the [filters](#filters): `required_flags`, `min_mapping_quality`, `only_merged`, `min_length`, `max_length`, `min_base_quality`, and seven more flags that `excluded_flags` can name; their reasons in `reads.filtered`. A file of 1.0 is that of a run with the default filters, and `report` reads both |
| 1.2 | The bases of the reference next to the reads and in the sequences they are on: `settings.around`, `strata[].flanks` and `reference_composition`. `report` reads 1.0, 1.1 and 1.2 |
| 1.3 | The kind of library: `settings.library`, `settings.treatment` and `strata[].deamination`. `report` reads 1.0 to 1.3, and draws a file before 1.3 as that of a double-stranded library without UDG, which it was counted as |
| 1.4 | `reads.md_differs_from_reference`, with the reference bases of every read from the FASTA when `-r` is given. `report` reads 1.0 to 1.4 |
| 1.5 | The identities of the reads: `strata[].identity`, and the statistics `strata[].edit_distance_stats` and `strata[].identity_stats`. `report` reads 1.0 to 1.5, and draws no identity plot for a file before 1.5 |
| 1.6 | How the reads of pairs were counted: `settings.pairs`, `reads.first_mates` and `reads.last_mates`. A run with reads of pairs counts other lengths, strands and damage than before unless `--pairs reads` is given. `report` reads 1.0 to 1.6, and draws a file before 1.6 as that of a run that counted each read as a molecule of its own, which it was |
| 1.7 | The masked positions: `settings.mask` and `reads.masked`. `report` reads 1.0 to 1.7, and draws a file before 1.7 as that of a run without a mask, which it was |
| 1.8 | The kind of library that the damage shows: `strata[].pattern`. `report` reads 1.0 to 1.8, and finds the kind in the counts of a file before 1.8 |

**Layout.** One key on a line; arrays of numbers on one line, and an entry of `counts` on one line. The white space carries no meaning.

## Plots

Unless `--no-plots` is given, `profile` draws four plots of all reads into `plots/`, as SVG files of 720 by 420 pixels:

| File | What it shows |
| --- | --- |
| `damage.svg` | The substitution frequencies of `frequencies.tsv` by position: the 5' end on the left with position 1 at its left edge, the 3' end on the right with position 1 at its right edge, both on one scale. `C>T` is red, `G>A` blue, the ten other substitutions grey. A position without a frequency, `NA` in the table, is a gap in the line |
| `lengths.svg` | A column for each length of `lengths.tsv`, both strands together, as high as the number of reads |
| `edit_distance.svg` | A column for each edit distance of `edit_distance.tsv` |
| `identity.svg` | A column for each whole percent of `identity.tsv`: the reads from 97.0 to 97.9 are the column at 97 |

These are the plots of a small mammoth sample:

![damage.svg](images/plots/damage.svg)

![lengths.svg](images/plots/lengths.svg)

![edit_distance.svg](images/plots/edit_distance.svg)

![identity.svg](images/plots/identity.svg)

| Option | Effect |
| --- | --- |
| `--plot-positions N` | Positions from each end in the damage plot: 25, or the window if it is smaller, unless given. More than `--window` is an error on the command line |
| `--ymax FREQUENCY` | The top of the frequency axis, above 0 and at most 1, to give the plots of several samples the same scale. A curve above it is cut off at the top edge. Without it, the axis ends at the first tick at or above the highest frequency shown |
| `--title TEXT` | The title of the four plots and of the report. Unless given, the file name of the input, or `standard input` for `-i -` |
| `--no-plots` | No `plots/` folder. The three options above still draw the plots of the report |
| `--no-report` | No `report.html`. With `--no-plots` as well nothing is drawn, and the three options above are an error on the command line |

A plot has a title, a subtitle with the number of reads, and a description for screen readers. Its text is text, not outlines, so it can be searched and edited. Each line and column has a name or count that most browsers show when the pointer rests on it. A plot holds no time, folder or version, and is the same file on every platform. The groups of `--by` are in the tables, the summary file and the report, not in `plots/`.

## Report

Unless `--no-report` is given, `profile` writes `report.html`, a page to open in a browser. It is a single file that loads nothing: its styles, its plots and a short script are part of it, so it can be sent by mail or kept with the results. Like every other file it holds no date and is the same on every platform; it names the version of this tool, the input as it was given and the reference file of `-r`.

From top to bottom:

- **All reads**: the number of reads used, of how many records; the damage of the [kind of library](#the-kind-of-library) at the first base of each end, with three decimals and named: unless told otherwise the `C>T` frequency at the first base of the 5' end and the `G>A` frequency at the last base of the 3' end, and after full UDG treatment `C>T in CpG`; the median read length, and the mean; the mean edit distance, with two decimals, and the mean identity. A line under them says which [kind of library the damage shows](#the-kind-the-damage-shows), and where that is not the kind counted, what shows it. Then the four plots of `plots/`, drawn by the same code with the same options, and, folded away, a table of the `C>T` and `G>A` frequencies at the positions of the damage plot, from both ends, with four decimals, and with `--treatment` the damage of the library at those positions too.
- **Groups**, with `--by` only: a table of the groups in `strata.tsv` that have at least `--min-reads-per-stratum` reads, in the order of the tables, with their reads, their share of the reads used, the two frequencies, the mean and median length, the mean edit distance and the mean identity. A click on a column heading sorts by it; a field above the table keeps the rows whose name contains the text, in any case. A click on a group shows its numbers and plots at the top of the page in place of those of all reads, titled with `--title` and the group's name, and puts `#view-N` into the address, so that a link can point to a group; `#view-0` and the row `all` go back to all reads.
- **The records of the input**: how many were read, left out for each reason that the filters of the run check, skipped for each reason, and used, as in the summary file, and of those the first and the last reads of pairs counted as ends of their fragments, if there were any, and with `--mask-bed` the reads with a masked base under them; then the settings of the run, the masked positions among them, the filters and the kind of library among them where they are not the default.

| Groups | In the report |
| --- | --- |
| Up to 100 | All of them, each with its plots |
| 101 to 1,000 | All in the table; the plots of the 100 with the most reads |
| More than 1,000 | The 1,000 with the most reads in the table, of those the 100 with the most reads with their plots. `strata.tsv` and the tables list all |

Groups with as many reads are taken in the order of the tables. The plots of a group take 25 to 30 kB: a report with those of 100 groups is 2 to 3 MB, and 76 groups of `jk2067` by reference sequence took 20 ms more than a run without the report.

The page needs no network and no server. Without the script, it shows all reads and the table of groups without links that work. It is also well-formed XML, so that a program can read the numbers out of it with an XML parser; the summary file is the better source. A dash is a frequency or length that cannot be given, such as the `C>T` frequency of a group without a `C` at the first position.

### Drawing again: `report`

```sh
damageprofiler-rs report -i results/damageprofiler-rs.json -o results/ \
    [--plot-positions 25] [--ymax 0.3] [--title TEXT] [--no-plots] [--no-report]
```

draws the plots and `report.html` again from the summary file, without the input. With the options of the run, the files are those that `profile` wrote, byte for byte; with others, those that `profile` would have written with them, for example with the same `--ymax` for several samples after the fact. `-i -` reads the summary file from standard input. The title is the file name of the run's input unless given, and `--plot-positions` can be at most the window of the run.

The counters are rebuilt from `counts`, `lengths`, `edit_distance` and `identity` of each entry; the curves and the statistics, which follow from them, are not read. A file of format 1.x is read, and keys that the plots and the report do not need are passed over, those that 1.2 added among them. The kind of library comes from the settings of 1.3; a name there that this version does not know is an error. A file before 1.5 has no identities: its plots and report are drawn without the identity plot and the mean identity, and `report` writes three plots. The kind that the damage shows comes from the counts, in a file of any format; `strata[].pattern` of 1.8 is not read. A file of 1.0 has no settings of the filters but `excluded_flags`, and is drawn as the run with the default filters that it was. Another format is exit code 3. A file that is not JSON, not a summary file of `profile`, or that has a value that does not fit is exit code 2, and the message names where the value is, such as `strata[0].counts[3].counts: 24 counts, for a window of 25`. Values that do not fit include a list of counts that is not as long as the window, two entries for the same kind of count, a context that does not go with its reference base, a number of reads that the reads of the two strands or the edit distances do not add up to, more lengths on a strand than reads, or fewer when no reads of pairs were counted as ends, more identities than reads, more reads of pairs than reads used, more reads with masked bases than reads used or any without a mask, and an identity that is not a percent with at most one decimal. Nothing is written then.

A summary file written by another version of this program is drawn; the footer of the page names both versions, and `report` says so on standard error. The groups stay text until they are drawn, so a file takes about its own size in memory: 43 MB for a file of 30 MB with 5,000 groups.

## The tables of mapDamage 2.2.3

`--emit mapdamage-2.2.3` writes four tables of mapDamage 2.2.3 as well, five with `-r`, in its layout, into `compat/mapdamage/results_<input>/`. `<input>` is the file name of the input without its last extension, as mapDamage names its folder, and `stdin` for `-i -`. They are counted in the same pass from the same reads, and the other files do not change with them.

| File | What it holds |
| --- | --- |
| `misincorporation.txt` | For every reference sequence of the header in the order of their names, both ends (`3p`, then `5p`), both strands and the positions 1 to 70: how often each reference base was counted, their total, the twelve substitutions, the four deletions (`A>-` …), the four insertions (`->A` …) and the soft-clipped bases (`S`) |
| `dnacomp.txt` | With `-r` only. For the same sequences, ends and strands, how often each base `A`, `C`, `G`, `T` was seen: at the 3' end the read bases at positions -70 to -1 and the 10 reference bases after the read at 1 to 10, at the 5' end the 10 reference bases before the read at -10 to -1 and the read bases at 1 to 70 |
| `lgdistribution.txt` | Reads that are not part of a pair, by strand and length |
| `5pCtoT_freq.txt` | The `C>T` frequency at the positions 1 to 25 of the 5' end, of all reference sequences and both strands |
| `3pGtoA_freq.txt` | The `G>A` frequency at the positions 1 to 25 of the 3' end |

MultiQC's mapDamage module reads the last three, and names the sample after the folder. The tables are counted as mapDamage counts, which is not how the tables of `profile` are counted:

- **Positions** are those of the aligned part of the read, lined up with the reference: an inserted and a deleted base each take a position, and clipped bases take none. A soft clip of `n` bases is counted in the column `S` at the positions 1 to `n` of its end.
- **A pair of read and reference base** is counted when both are `A`, `C`, `G`, `T` or a gap. The reference base is counted once in its column, and the pair once more if the two differ, so a deleted base counts as a reference base. An `N` on either side is not counted.
- **The length** of a read in `lgdistribution.txt` is the span of its alignment on the reference, deletions and skipped regions included, and only reads without the flag `paired` have one.
- **A frequency** is the count of the substitution divided by the count of its reference base, deletions of it included; 0 when that is 0. It is written as R writes numbers: up to 15 significant digits, as few as give the number, and `5e-04` where that is narrower than `0.0005`.
- **`dnacomp.txt`** counts the bases of the aligned part of the read, without its soft clips, from each end, and the 10 reference bases next to the aligned part, on the strand of the molecule: complemented for a reverse-strand read. A clipped end gets its reference bases here, as in mapDamage, though the tables of `profile` give it none. Other bases than `A`, `C`, `G`, `T` are not counted.
- **70, 25 and 10 positions** are the defaults of mapDamage's `--length`, `--readplot` and `--around`; `--window` and `--around` of `profile` do not change them.

Which reads are counted is decided as for the other files: the [filters](#filters), `--references`, `--regions`, `--subsample` and `--max-reads` apply. The flags that `profile` leaves out unless told otherwise are those that mapDamage always leaves out. `--min-baseq Q` does what mapDamage's `-Q Q` does: a read base below `Q` and the reference base under it are not counted but keep their position, soft-clipped bases are counted whatever their quality, and the tables have mapDamage's line about it. `--by` does not split these tables.

With `-r` the reference bases come from the FASTA, as in mapDamage. Without it they come from the `MD` tags, so the tables other than `dnacomp.txt` can be written without `-r`, which mapDamage always needs. The second line of the two tables with comments then says `the MD tags of its reads as reference` in place of the FASTA file. The first line names this program and its version, and says that the layout is mapDamage's.

Where they differ from mapDamage's tables, [docs/deviations.md](deviations.md#mapdamage-223) says so, D-21 to D-26: the first line, the order of the lengths, skipped regions, reads without qualities, reads past the end of their sequence, and sums too large for R. The cases under `tests/golden/mapdamage/` were recorded from the pinned mapDamage and are compared by `tests/mapdamage.rs`, and `cargo xtask differential` compares seven runs on real data ([tests/differential/record.md](../tests/differential/record.md)). The numbers of the frequency files were compared with R 4.4.2 of the same container: 16,888 fractions in `tests/golden/r/number-formatting`, and a million more once.

**Programs that read them.** MultiQC's mapDamage module reads the frequency files and `lgdistribution.txt` of `profile` as it reads mapDamage's (`cargo xtask differential`). gargammel 1.3.1 reads `misincorporation.txt`: `mapDamage2prof` turns it into the profiles of its simulator, and `deamSim -mapdamage` puts damage on fragments at its rates. From the table of `profile` both make what they make of mapDamage's, byte for byte (`tests/downstream.rs` on recorded runs, and `cargo xtask differential` on real data). gargammel takes the fourth line of the table for its column names. With `--min-baseq`, as with mapDamage's `-Q`, the fourth line is the comment about base qualities, and gargammel stops with `wrong header field`; without that line, for example after `grep -v '^# Bases with a Phred score'`, it reads the table. pmd-mask 0.3.2, which masks bases by the frequencies of `misincorporation.txt`, finds the same lengths and masks the same bases with both tables (`tests/validation/pmd-mask`).

Not written: `dnacomp_genome.csv`, which mapDamage writes with its statistics and which `reference_composition` stands in for, mapDamage's plots, and its Bayesian estimates (M5). Its options `--length`, `--readplot` and `--merge-reference-sequences` have no counterpart.

## The files of PMDtools 0.60

`--emit pmdtools-0.60` writes three files into `compat/pmdtools/`, as PMDtools 0.60 writes them to standard output with `--deamination`, `--platypus` and `--first`. `--treatment` gives the treatment: `none` is PMDtools without an option, `half` its `--UDGhalf` and `full` its `--CpG`. They are counted in the same pass from the same reads, and the other files do not change with them.

| File | What it holds |
| --- | --- |
| `deamination.txt` | At the positions 0 to 29 from each end of the molecule, of the reference `C` counted at the 5' end and the reference `G` counted at the 3' end, the share under each read base: `CT`, `CA`, `CG`, `CC` from the 5' end, `GA`, `GT`, `GC`, `GG` from the 3' end. Five decimals, `0.00000` where the count is 0. Which reference bases are counted is the treatment's, as in [the kind of library](#the-kind-of-library): every one, those in CpG context and those at position 0, or those in CpG context |
| `platypus.txt` | At the same positions, for each of the 16 pairs of reference and read base and each end, the share of the reference base under that read base; first outside CpG context, then of `C` and `G` in it (`_CpG_5`, `_CpG_3`). Every reference base is counted whatever the treatment. Up to four decimals, `0` where the count is 0 |
| `first.txt` | `C>T_at_1st_position_and_SE:`, the share of `T` of the reference `C` at the first base of the 5' end under a read `C` or `T`, and its standard error √(f(1 − f)/n); with `--treatment full` of those in CpG context. `nan` where there is none, and as standard error where the share is 0 |

The positions are those of `profile`, from 0: clipped and inserted bases take one, deleted bases none. A base of the read or the reference other than `A`, `C`, `G` and `T` is not counted, and neither is one below `--min-baseq`, as with PMDtools' `-q`. The numbers are written as Python 3 writes them, as PMDtools does, and each row of the two tables ends in a tab, as there.

Which reads are counted is decided as for the other files: the [filters](#filters), `--references`, `--regions`, `--subsample` and `--max-reads` apply. Beyond those, reads with hard clips, padding or skipped regions and reads without base qualities are left out, as PMDtools leaves them out, and standard error says how many. `--library` and `--by` do not change these files; PMDtools has no table for the 3' end of a single-stranded library.

Where they differ from PMDtools' files, [docs/deviations.md](deviations.md#pmdtools-060) says so, D-27 to D-33: the CpG context of a base next to the ends of the read, a deletion or an insertion, read bases after a deletion in a clipped read, reads without `MD` tags, letters other than `A`, `C`, `G`, `T`, `N`, `Y` and `R`, and flags. `--first` fails in PMDtools 0.60; `first.txt` is what it computes. The cases under `tests/golden/pmdtools/` were recorded from the pinned PMDtools and are compared by `tests/pmdtools.rs`, and `cargo xtask differential` compares runs on real data ([tests/differential/record.md](../tests/differential/record.md)).

Not written: PMDtools' other outputs. The PMD scores of the reads come from [`score`](score-output.md), or from [the same pass](#scores-in-the-same-pass).

## Scores in the same pass

```sh
damageprofiler-rs profile -i sample.bam -o results/ --score-output scored.bam --score-table scores.tsv
```

writes what [`score`](score-output.md) writes, while the input is read once. The files of the profile and those of the scores are the same as from two runs; only the command line in the `@PG` line of the reads differs.

| `profile` | `score` |
| --- | --- |
| `--score-output`, `--score-table` | `--output`, `--table` |
| `--score-output-format` | `--output-format` |
| `--score-threshold`, `--score-upper-threshold` | `--threshold`, `--upper-threshold` |
| `--score-no-tag` | `--no-tag` |
| `-r`, `--library`, `--treatment`, `--min-baseq`, `--threads` | the same; they hold for the profile and the scores |

- **Every read of the input is scored and written**, whichever are counted: the [filters](#filters), `--references`, `--regions` and `--subsample` are for the profile only. The whole input is read, also if it has an [index](#the-index). `--max-reads` ends the pass early and cannot be combined with scores.
- **Every read that is chosen is counted**, whatever its score. For a profile of the reads above a threshold, run `profile` on the file that holds them.
- `--mask-bed` does not change the scores.
- An input that `score` cannot work on ends the run, also if `profile` alone would leave the read out: a mapped read without an `MD` tag needs `-r`.
- For the scores of PMDtools, with its slips, use `score --compat pmdtools-0.60`.
- If the run ends with an error, the files of the scores may be incomplete, and none of the profile is written.

## Exit codes

0 on success, also when no read was counted: the tables then have their header line and no counts, `frequencies.tsv` has `NA`, and `strata[].length` is `null`. 1 for an error on the command line. 2 for an error in the input: a file that is missing, empty, cut off inside a record or not an alignment file, a malformed record, a reference that does not fit, a CRAM file without its reference, a BED file with a line that is no region, a list of places of which the input has none. 3 for a CRAM file of a version other than 3.0 and 3.1.
