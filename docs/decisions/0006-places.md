# 0006: The reads of some places are those that samtools takes, and an index only saves time

| | |
| --- | --- |
| Status | Accepted on 2026-12-19 |
| Issue | M2-06 |
| Question | [PLAN.md](../../PLAN.md), section 5: the options `--regions`, `--references` and `--references-file`; milestone M2: "Region and reference restriction, using the index when present" |
| Code | [`selection.rs`](../../crates/damageprofiler-core/src/selection.rs), [`source/index.rs`](../../crates/damageprofiler-core/src/source/index.rs), `AlignmentFile::read_only` in [`source.rs`](../../crates/damageprofiler-core/src/source.rs) |
| Evidence | The tables below; [`tests/reads_of_some_places.rs`](../../crates/damageprofiler-core/tests/reads_of_some_places.rs), [`tests/places.rs`](../../crates/damageprofiler-rs/tests/places.rs), the tests in `source.rs` and `source/index.rs`, and `an_index_leads_to_every_read_of_a_file_of_any_program` in [`tests/cram_reads_fixtures.rs`](../../crates/damageprofiler-core/tests/cram_reads_fixtures.rs) |

## Decision

- **`profile` takes `--references NAMES`, `--references-file FILE` and `--regions BED`.** With one of them only the reads at those places are counted.
- **A read is chosen as `samtools view -L` chooses it.** Its alignment and a region share at least one position of the reference. The cases at the edges are in the next section.
- **Reads elsewhere are in no number.** Not in a table, not in a group, and not in `reads.records` of the summary file. The output is that of a file which holds the chosen reads alone.
- **An index next to the input is used, and changes nothing.** `.csi` or `.bai` for BAM, `.crai` for CRAM. The files are the same with it and without it, byte for byte; nothing in them says whether there was one.
- **An index that is older than the input is used, with a warning.** One that cannot be read, or that cannot be the index of this file, is not used, with a warning, and the whole file is read. `--no-index` reads the whole file in any case.
- **A name that the input does not have is a warning; a list with no known name is an error** (exit code 2).
- **`legacy` has none of these options.** It has the command line of DamageProfiler 1.1.

Four of these are choices between things that would both work, and they are yours to overrule: what happens to the reads elsewhere, what an old index is worth, what an unusable index is worth, and what an unknown name is worth. Each has its section.

## Setting

Apple M3 Max, 16 cores, macOS 27.2.1, rustc 1.100.1, hyperfine 2.0.0, five runs each after one warm-up. The input is HG00096 chromosome 20 of the 1000 Genomes Project (`hg00096-chr20` in `data/datasets.toml`): a BAM file of 318 MB with 2,931,500 records, all of them on sequence `20` of 86 in the header, and the same records as CRAM 3.1 (172 MB, 294 slices). The indexes were written by samtools 1.25.

## Which reads

What "the reads of a region" means was not decided here but taken from samtools, so that a count from this tool and a count from `samtools view -c -L` on the same file agree. Where the rule is not obvious, samtools 1.25 was asked, on reads made for the question ([`at_the_edge.sam`](../../tests/fixtures/regions/at_the_edge.sam)):

| Read | Region | Chosen |
| --- | --- | --- |
| Ends at the position before the region | 100 to 200 | No |
| Covers one position of the region, at either end | 100 to 200 | Yes |
| Has the region in a deletion (`D`) or a skip (`N`) | 100 to 200 | Yes |
| Reaches the region only with clipped or inserted bases | 100 to 200 | No |
| Mapped, without a CIGAR string, placed in the region | 100 to 200 | Yes |
| Unmapped, placed in the region with its mate | 100 to 200 | Yes |
| Unmapped, placed before the region, with a CIGAR string that reaches into it | 325 to 335 | No |
| Covers the positions before and after | 400 to 400, a line whose start and end are equal | Yes |
| Ends at the position before, or begins at the position after | 400 to 400 | No |

Three of these rows were found by a test that failed, not foreseen:

- **A line without a position.** The first version dropped a BED line with equal start and end, as holding nothing. samtools takes the reads that go over that place, and three reads of the fixture with long skips showed it.
- **Unmapped reads with a CIGAR string.** The fixtures had no such read, and all tests passed. The file of the 1000 Genomes Project has 4,680 of them. This tool counted 19,893 records for a BED file where samtools counted 19,883. A read that is unmapped is now at its one position whatever its CIGAR string says, and the fixtures have such reads.
- **Reads past the end of a sequence**, under "The index" below.

The fixture for the rest is [`make_regions.sh`](../../tests/fixtures/make_regions.sh): 1,496 generated reads on four sequences, dense where the regions have their borders and at the borders of the bins of an index, with reads that skip hundreds of thousands of positions, pairs, unmapped mates, and 50 reads on no sequence. For four BED files and two lists of names it records what samtools took. The tests hold three things against those lists: the reads that a selection holds, one by one, from SAM, BAM and CRAM; the counts of a run, which have to be those of a run on a file with the listed reads alone; and the same with groups, a share of the reads and a stop at a number of reads.

On the real file, three BED files give the number of records that samtools gives, from BAM and from CRAM:

| BED file | Records, this tool and `samtools view -c -L` |
| --- | --- |
| One region of 1,000,000 positions | 50,620 |
| 2,000 regions of 120 positions, spread over the sequence | 19,883 |
| 25,000 single positions, spread over the sequence | 108,585 |

That is a count and not a comparison read by read.

## The reads elsewhere: in no number

`reads.records` could have stayed the number of records in the file, with a new counter for the records outside the places, as `reads.not_sampled` counts the records outside the share of `--subsample`.

It is not, because that number cannot be had without reading the whole file, and then an index would save little: the output would differ with and without one, or the index would be good for nothing but skipping the decoding. With the reads elsewhere in no number, the output says the same in both cases and a test can hold the two against each other.

What is lost: the summary file does not say how many records the input has. `samtools idxstats` says it from the index.

## The index

An index does not choose reads. It leaves out parts of the file, and the selection is asked about every record that is read, as it is when the whole file is read. So an index can only be wrong by leaving out too much.

**BAM.** An index (`.bai`, `.csi`) gives, for a stretch of a sequence, the places in the file between which its reads lie. The stretches of all regions are sorted and joined, and the file is read from one to the next. The reader never goes back: a stretch that begins before the place that was read last begins there instead. Every record therefore comes once and in the order of the file, whatever the index says, and a test with 1,250 made-up selections checks it together with the rest.

The bins of a stretch are looked up directly and not through the library's query, which goes through all bins of a sequence for every region: 25,000 regions on a human chromosome would be 25,000 walks through some thousands of bins. A test holds the two against each other on 6,000 stretches, at the borders of bins and elsewhere.

**CRAM.** An index (`.crai`) names every slice with its sequence, its first position, the number of positions it covers, and the place of its container in the file. The containers with a slice that can hold a read of the places are handed to the reader one after the other, as if they were the file.

What the index says of a slice is what the slice says of itself, and that turned out not to be where its reads are: samtools, from 1.3.1 to 1.25, has a slice end with its sequence when a read of the slice reaches past the end of the sequence. A region past the end chooses such a read when the whole file is read, and the index led past it. A slice that reaches the end of its sequence now counts as going on without end.

For 153 of the 173 CRAM fixtures, written by samtools 1.3.1 to 1.25, Picard, scramble and cramtools, [`indexes.tsv`](../../tests/fixtures/cram/indexes.tsv) has the index that samtools 1.25 writes. In the 151 of them that hold records this tool reads, every read is looked up by its first position alone and by its last alone: 5,030 lookups, 12 of the files from old htsjdk, 106 of the reads past the end of their sequence. samtools does not index the other 20 files: 18 of Picard 2.18.9 and cramtools, in whose slice headers it finds negative numbers that it does not permit, and two of newer Picard that it takes for unsorted.

### What an index saves

Seconds, mean of five runs. "Whole" is the same run with `--no-index`.

| Places | Records | BAM, 1 thread: index | whole | BAM, 16 threads: index | whole |
| --- | ---: | ---: | ---: | ---: | ---: |
| One region of 1,000,000 positions | 50,620 | 0.073 | 0.956 | 0.018 | 0.218 |
| 2,000 regions of 120 positions | 19,883 | 0.488 | 0.943 | 0.218 | 0.215 |
| 25,000 single positions | 108,585 | 1.046 | 1.055 | 0.223 | 0.218 |
| `--references 20`: every read | 2,931,500 | 3.966 | 4.027 | 0.345 | 0.340 |
| `--references MT`: no read | 0 | 0.003 | 0.883 | 0.004 | 0.215 |

| Places | Records | CRAM, 1 thread: index | whole | CRAM, 16 threads: index | whole |
| --- | ---: | ---: | ---: | ---: | ---: |
| One region of 1,000,000 positions | 50,620 | 0.107 | 1.952 | 0.045 | 0.257 |
| 2,000 regions of 120 positions | 19,883 | 1.942 | 1.947 | 0.250 | 0.249 |
| 25,000 single positions | 108,585 | 2.068 | 2.057 | 0.259 | 0.261 |
| `--references 20`: every read | 2,931,500 | 4.505 | 4.488 | 0.493 | 0.496 |
| `--references MT`: no read | 0 | 0.003 | 1.901 | 0.003 | 0.249 |

The standard deviations are below 0.035 s everywhere.

- **Places that are close together are had much sooner.** One region takes a twelfth or thirteenth of the time from BAM, and an eighteenth (one thread) or a sixth (sixteen) from CRAM. A sequence without reads takes no time.
- **Places spread over everything are not had sooner.** An index of a BAM file knows the file by stretches of 16,384 positions, and 25,000 positions on 63 million touch every one of them. A CRAM file is known by slices of some thousands of reads, here 10,000, and 2,000 regions already touch every slice.
- **Where an index saves nothing, it costs nothing that shows.** The largest difference in its disfavour is 0.017 s on 4.5 s, less than the runs differ among themselves.
- **A selection without an index is quick too**, since a record outside the places is not decoded: 0.9 s where counting every read takes 4.0 s. A CRAM file takes twice as long as a BAM file for it, because the place of a record is not known before its container is unpacked.

### How far apart two stretches are read as two

Going to another place of a BAM file costs something, and reading on to it costs something. Which is less depends on who unpacks.

| Stretches closer than this are read as one | 2,000 regions, 1 thread | 16 threads |
| --- | ---: | ---: |
| 16 KiB | 0.492 | |
| 64 KiB, one block | 0.491 | 1.655 |
| 128 KiB | 0.794 | |
| 256 KiB | | 0.267 |
| 1 MiB | | 0.217 |

On one thread, going elsewhere is a seek in the file and a block that is unpacked a second time at most, and it pays as soon as one block is left out: 64 KiB. With threads of their own that unpack, the library stops its reading thread and starts another for every place that is gone to, and the 2,000 regions take 1.4 s longer for it. There the limit is 1 MiB, with which the regions take as long as the whole file. So on several threads an index is of use for places that are megabytes of the file apart, and of no use, and no harm, for regions that are spread.

## An old index: used, with a warning

An index says where the reads were when it was written. If the file was sorted again, filtered or replaced since, the index leads to other places, and nothing in either file says so. The one sign there is, is that the index is older than the file.

- *Use it and warn.* This is what samtools does for a BAM file: "The index file is older than the data file", and it reads on.
- *Do not use it, warn, and read the whole file.* Never wrong, and slower.

The first is taken. The time of a file is a weak sign: a copy, a download or a checkout gives two files their times in no order, and a pipeline that stages its inputs would lose the index every other time without anything being wrong. The tests met this themselves: on macOS a copy keeps the time of the original, and the fixtures of a checkout are as old as the checkout made them. A warning that the user of samtools knows, and the same behaviour, is the smaller surprise.

What it costs: a run with an index that really is stale gives wrong counts, with a warning and exit code 0. `--no-index` is the way out, and the warning names it.

## An index that cannot be used: left aside, with a warning

An index that is no index, that is for a file with another number of reference sequences, or that names a place beyond the end of the file cannot be right. The run could end there. It reads the whole file instead and says why: nobody asked for the index, the result is the same, and a pipeline does not fail for a file that it did not need.

An index that is wrong and passes these checks is the index of another file with the same sequences. It is found out only if the reading goes wrong, which it need not. When it does, the error says that the input was read by an index, that records are numbered as they were read, and that `--no-index` reads the whole input.

## A name that the input does not have

`--references chr1,chrM` on a file whose sequences are `1` and `MT` is the mistake to expect. Three answers were possible: an error for any unknown name, a warning, or nothing.

- A list of names is often written for a reference and used on many files, some of which lack a sequence. An error for one unknown name would make such a list useless, so one unknown name among known ones is a warning, with the number of such names and the first ten.
- A list of which not one name is known chooses nothing, and the run would end with tables of zeros and exit code 0. That is the mistake above, and it is an error: the message gives a name of the list and a name of the header, side by side.

samtools 1.25 ends in neither case with an error: `view -L` says nothing of an unknown name when it reads the whole file, and warns of it when it goes by the index (`-M`).

## Consequences

- The summary file has `settings.references` and `settings.regions`, and `reads.records` is the number of records at the chosen places.
- A record that cannot be read in a part of the file that an index leaves out is not noticed, where a run on the whole file ends with an error. A file that was cut off is still noticed: the end of the file is looked at in any case.
- The number of a record in an error message counts the records that were read when an index was used.
- `noodles-csi` is used directly, through the `csi` feature of `noodles`. It was in the tree already.
- [`indexes.tsv`](../../tests/fixtures/cram/indexes.tsv) has to be written again with `make_cram_indexes.sh` when CRAM fixtures are added or changed.

## Not done, not measured

- **Indexes written by other programs than samtools 1.25** were not tried: not those of htsjdk or Picard, of sambamba, or of older samtools. For the 20 CRAM fixtures that samtools does not index, there is no index to try.
- **A file with reads on many sequences** was not timed. The file here has all its reads on one of 86, which is the best case for `--references` of another sequence and tells nothing new for a sequence in the middle of a genome.
- **A CRAM file without an index unpacks every container**, though a slice says where its reads are and the containers elsewhere could be passed over. That would save the unpacking in the "whole" columns for CRAM, and it would work on standard input. It is left for when someone needs it.
- **Scattered regions on several threads** get nothing from an index of a BAM file, as the last table shows. A reader that keeps its threads over a seek would change that; the library's does not.
- **The counts on the real file** were compared with samtools as numbers of records, not read by read.
- **`--mask-bed`**, which leaves positions out of the counting instead of choosing reads, is issue M4-08.

## Reproduce

```sh
tests/fixtures/make_regions.sh          # the fixtures and the lists of samtools; needs samtools 1.25, bgzip, python3
tests/fixtures/make_cram_indexes.sh     # the indexes of the CRAM fixtures
cargo test -p damageprofiler-core --test reads_of_some_places --test cram_reads_fixtures
cargo test -p damageprofiler-core --lib source
cargo test -p damageprofiler-rs --test places
```

The timings: `samtools index` on the BAM file of `hg00096-chr20` and on a CRAM 3.1 copy of it, then

```sh
hyperfine --warmup 1 --runs 5 \
    'damageprofiler-rs profile -i hg.bam -o out --regions one.bed' \
    'damageprofiler-rs profile -i hg.bam -o out --regions one.bed --no-index'
```

with `one.bed` holding `20 30000000 31000000`, and the same for the other places, for `-@ 16`, and for the CRAM file with `-r`. The two larger BED files were drawn at random and are not kept.
