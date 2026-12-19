# Output of `damageprofiler-rs profile`

```sh
damageprofiler-rs profile -i sample.bam -o results/ [-r reference.fa] [--window 25] [--threads 1]
```

writes six files into the output directory. This page says what is in them.

The input is SAM, BAM, or SAM compressed with `bgzip`; which one is decided by content, not by the file name. `-i -` reads standard input. With `-r`, the FASTA is compared with the header of the input first: a sequence of another length, or a FASTA with none of the header's sequences, ends the run. The layout of the tables is meant to stay; the summary file `damageprofiler-rs.json` has format version 0.1 and may change until its schema is published.

## Which reads are counted

- Unmapped, secondary, supplementary, QC-fail and duplicate reads are left out.
- A read whose `MD` tag does not fit its CIGAR or sequence is counted with bases from the reference if `-r` was given. Without `-r` it is skipped.
- A read without usable `MD` tag that runs past the end of its reference sequence, or that is not placed on one, is skipped.
- A read without any `MD` tag when `-r` was not given ends the run with an error.

Skipped reads are counted in the summary file by reason, and the first ten are named on standard error.

## Positions

Positions are counted on the sequenced molecule, from each of its ends, and start at 1: position 1 at the 5' end is the first base of the molecule, position 1 at the 3' end its last. A reverse-strand read is turned around first, so its 5' end is the last base of the stored sequence, and its bases and the reference bases under them are complemented.

Soft-clipped and hard-clipped bases belong to the molecule. They shift the positions of the bases after them and count towards the length, but they appear in no table.

A deleted reference base has no base in the read. Seen from the 5' end it has the position of the read base that follows it, seen from the 3' end that of the read base before it.

`--window` sets how many positions from each end are in the tables: 25 unless given.

`--threads`, or `-@`, sets how many threads work: 1 unless given. The files are the same, byte for byte, for any number, and so are the messages and the exit code.

## Symbols

`A`, `C`, `G`, `T`; `N` for anything else, which includes ambiguity codes; `-` for no base: as reference symbol under an inserted base, as read symbol over a deleted one. Lowercase letters of the reference are read as uppercase.

## The tables

All tables are tab-separated with one header line. The first column, `stratum`, is `all`; it is there so that the layout does not change when reads can be grouped.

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

A `C` is in CpG context when the next reference base is `G`, a `G` when the one before is `C`, on the forward strand of the reference. With `MD` tags the bases next to an alignment are not known, so a `C` or `G` at its edge is `unknown`; with `-r` and reads without tags they are known.

### `frequencies.tsv`

One row per end and position, both strands together.

| Column | Content |
| --- | --- |
| `A`, `C`, `G`, `T` | How often this reference base was under an `A`, `C`, `G` or `T` of the read |
| `A>C` … `T>G` | The share of that reference base which the read shows as the other base: the count of the pair divided by the column of the reference base. `NA` where that column is 0 |

`C>T` at the 5' end and `G>A` at the 3' end are the damage curves of a double-stranded library. For reads without clipped bases, insertions and deletions they are the numbers of DamageProfiler's `5pCtoT_freq.txt` and `3pGtoA_freq.txt`.

### `lengths.tsv`

`strand`, `length`, `count`: the number of reads per strand and molecule length, clipped bases included.

### `edit_distance.tsv`

`edit_distance`, `count`: the number of reads per edit distance, which is mismatches plus inserted plus deleted bases. Only two equal bases out of `A`, `C`, `G`, `T` are a match. Clipped bases do not count.

### `composition.tsv`

One row per end, strand and position with the number of read bases `A`, `C`, `G`, `T` and `N` there. Inserted bases are in it; clipped bases and deletions are not.

## `damageprofiler-rs.json`

| Key | Content |
| --- | --- |
| `tool_name`, `tool_version`, `format_version` | `damageprofiler-rs`, its version, and the version of this layout |
| `input`, `reference` | The files as they were named on the command line; `reference` is `null` without `-r` |
| `settings` | `command`, `positions` (`native`), `window`, `excluded_flags` |
| `reads.records` | Records in the input |
| `reads.used` | Reads that were counted |
| `reads.filtered` | Reads left out, by flag. A read with several of the flags is counted under the first of `unmapped`, `secondary`, `supplementary`, `qc_fail`, `duplicate` |
| `reads.skipped` | Reads skipped, by reason: `md_unusable`, `past_reference_end`, `unplaced` |
| `reads.md_replaced_by_reference` | Reads with an unusable `MD` tag whose bases came from the reference |
| `strata[].name`, `reads`, `reads_forward`, `reads_reverse` | The one stratum `all` and its reads |
| `strata[].length` | `mean`, `median`, `std_dev` (with n − 1 in the denominator; 0 for one read), `min`, `max` of the molecule lengths; `null` without reads |
| `strata[].damage` | For `5p` and `3p`, the curves `C>T` and `G>A` of `frequencies.tsv` as arrays, position 1 first; `null` where the table has `NA` |

## Exit codes

0 on success, also when no read was counted: the tables then have their header line and no counts, `frequencies.tsv` has `NA`, and `strata[].length` is `null`. 1 for an error on the command line. 2 for an error in the input: a file that is missing, empty, cut off inside a record or not an alignment file, a malformed record, a reference that does not fit. 3 for CRAM input, which this version cannot read yet.
