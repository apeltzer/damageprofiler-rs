# Output of `damageprofiler-rs profile`

```sh
damageprofiler-rs profile -i sample.bam -o results/ [-r reference.fa] [--window 25] \
    [--by reference,library] [--min-reads-per-stratum 1] \
    [--subsample 0.1] [--seed 0] [--max-reads 1000000] [--threads 1]
```

writes seven files into the output directory. This page says what is in them.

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

## Fewer reads

Two options count fewer reads than the input has. Neither changes how a read is counted, and both can be given together.

### `--subsample FRACTION`: a random share

`--subsample 0.1` counts about one read in ten. The fraction is above 0 and at most 1.

Whether a record belongs to the share depends on its read name and on `--seed`, and on nothing else:

- The same reads are chosen for any number of threads, from SAM and from BAM, in any order of the records, on any machine, and in the next run. `--seed` is 0 unless given; another seed chooses other reads.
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
| `reads_forward`, `reads_reverse` | Of these, on the forward and on the reverse strand |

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
| `settings` | `command`, `positions` (`native`), `window`, `excluded_flags`, `by` (the keys as a list, `read_group` with an underscore; empty without `--by`), `min_reads_per_stratum`, `subsample` (the fraction) and `seed` (both `null` without `--subsample`), `max_reads` (`null` without `--max-reads`) |
| `reads.records` | Records that were read from the input: all of them, unless the run stopped at `--max-reads` |
| `reads.stopped_at_max_reads` | `true` if the run stopped because `--max-reads` reads were counted, `false` otherwise |
| `reads.not_sampled` | Records outside the share of `--subsample`; 0 without it |
| `reads.used` | Reads that were counted |
| `reads.filtered` | Reads left out, by flag. A read with several of the flags is counted under the first of `unmapped`, `secondary`, `supplementary`, `qc_fail`, `duplicate` |
| `reads.skipped` | Reads skipped, by reason: `md_unusable`, `past_reference_end`, `unplaced` |
| `reads.md_replaced_by_reference` | Reads with an unusable `MD` tag whose bases came from the reference |
| `strata_counted` | Number of groups that were counted, `all` not among them; 0 without `--by`. It can be larger than the number of entries in `strata`, which leaves out groups below `--min-reads-per-stratum` |
| `strata[].name`, `reads`, `reads_forward`, `reads_reverse` | `all` first, then every group that is in the tables, with its reads |
| `strata[].keys` | For a group, its value for each key, written as in the name. `all` has no such entry |
| `strata[].length` | `mean`, `median`, `std_dev` (with n − 1 in the denominator; 0 for one read), `min`, `max` of the molecule lengths; `null` without reads |
| `strata[].damage` | For `5p` and `3p`, the curves `C>T` and `G>A` of `frequencies.tsv` as arrays, position 1 first; `null` where the table has `NA` |

## Exit codes

0 on success, also when no read was counted: the tables then have their header line and no counts, `frequencies.tsv` has `NA`, and `strata[].length` is `null`. 1 for an error on the command line. 2 for an error in the input: a file that is missing, empty, cut off inside a record or not an alignment file, a malformed record, a reference that does not fit. 3 for CRAM input, which this version cannot read yet.
