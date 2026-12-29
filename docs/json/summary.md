<!-- Written by `cargo xtask docs` from a schema. Change the schema, not this page. -->

# `damageprofiler-rs.json`

The summary file that [`profile`](../commands/profile.md) writes and that `report`, `fit` and `trim --profile` read. A program that reads it needs no other file. [Output of profile](../profile-output.md#damageprofiler-rsjson) explains the terms and lists the changes from version to version.

This page is made from the JSON Schema of format 1.8, [`schema/damageprofiler-rs-1.8.schema.json`](../../schema/damageprofiler-rs-1.8.schema.json). A name in `{}` stands for each of its parts, `[]` for each entry of an array.

## The whole file

| Key | Value | Meaning |
| --- | --- | --- |
| `tool_name` | `"damageprofiler-rs"` | Always the same, to recognise the file. |
| `tool_version` | string | The version of the program that wrote the file. |
| `format_version` | `"1.8"` | The version of this layout. |
| `input` | string | The input as it was named on the command line; `-` for standard input. |
| `reference` | string or null | The FASTA file as it was named with -r; null without one. |
| `settings` | object | How the run was set: the options, with their defaults where they were not given. |
| `reads` | object | What happened to the records of the input. |
| `reference_composition` | object or null | The bases of the reference sequences that counted reads lie on, each sequence once, whatever their case; N is every other letter. Null unless reference bases next to the reads were counted (settings.around above 0). |
| `strata_counted` | integer | Groups that were counted, all reads not among them; 0 without `--by`. It can be larger than the number of groups in `strata`, which leaves out those below `--min-reads-per-stratum`. |
| `strata` | array of objects | All reads first, then each group that the tables hold, in their order. |

## In `settings`

| Key | Value | Meaning |
| --- | --- | --- |
| `command` | `"profile"` | The command that wrote the file. |
| `positions` | `"native"` | The positions are those of this tool: counted from both ends of the molecule, clipped bases included. |
| `window` | integer | Positions from each end. |
| `around` | integer | Reference bases counted next to each end of a molecule; 0 without a reference. |
| `library` | `"ds"`, `"ss"` | The kind of library of `--library`: double-stranded, whose damage shows as G>A at the 3' end, or single-stranded, whose damage shows as C>T there. ds unless given. |
| `treatment` | `"none"`, `"half"`, `"full"` | The treatment with UDG of `--treatment`: none, after which every C keeps its damage; half, after which Cs in CpG context and the first and the last base of a molecule keep theirs; full, after which only Cs in CpG context keep theirs. none unless given. |
| `pairs` | `"fragments"`, `"reads"` | How the reads of pairs that were not merged were counted, as `--pairs` says: fragments, the first read of a pair as the 5' end of its fragment, the last read as its 3' end and the template length of a proper pair as its length; reads, each read as a molecule with two ends and its own length. fragments unless given. |
| `excluded_flags` | array of `"unmapped"`, `"secondary"`, `"supplementary"`, `"qc_fail"`, `"duplicate"`, `"paired"`, `"proper_pair"`, `"mate_unmapped"`, `"reverse"`, `"mate_reverse"`, `"first"`, `"last"` | A read with any of these flags is left out. Unmapped reads always are. |
| `required_flags` | array of `"unmapped"`, `"secondary"`, `"supplementary"`, `"qc_fail"`, `"duplicate"`, `"paired"`, `"proper_pair"`, `"mate_unmapped"`, `"reverse"`, `"mate_reverse"`, `"first"`, `"last"` | A read without all of these flags is left out. |
| `min_mapping_quality` | integer | A read with a lower mapping quality is left out; one whose mapping quality is not available (255) is not. |
| `only_merged` | boolean | Whether only reads whose names begin with M\_ or MT\_ were counted. |
| `min_length` | integer or null | A shorter molecule is left out; null without `--min-length`. |
| `max_length` | integer or null | A longer molecule is left out; null without `--max-length`. |
| `min_base_quality` | integer | A read base below this quality and the reference base it is aligned to are not counted, and a read without qualities is left out; 0 counts every base. |
| `by` | array of `"reference"`, `"sample"`, `"library"`, `"read_group"` | The keys of `--by`; empty without it. |
| `min_reads_per_stratum` | integer | A smaller group is counted but is in no table but strata.tsv, and not in this file. |
| `subsample` | number or null | The fraction of `--subsample`; null without it. |
| `seed` | integer or null | The seed of `--subsample`; null without `--subsample`. |
| `max_reads` | integer or null | The number of `--max-reads`; null without it. |
| `references` | array of strings or null | The names given with `--references` or `--references-file` that the input has, in the order of its header; null without them. |
| `regions` | object or null | The BED file of `--regions`, the number of regions once those that overlap or touch are joined, and the positions in them; null without it. |
| `regions.file` | string | The file as it was named on the command line. |
| `regions.regions` | integer | Regions, after those that overlap or touch were joined. |
| `regions.positions` | integer | Positions in them. |
| `mask` | object or null | The BED file of `--mask-bed`, whose positions were counted with N as the reference base: the number of its stretches once those that overlap or touch are joined, and the positions in them; null without it. |
| `mask.file` | string | The file as it was named on the command line. |
| `mask.regions` | integer | Regions, after those that overlap or touch were joined. |
| `mask.positions` | integer | Positions in them. |

## In `reads`

| Key | Value | Meaning |
| --- | --- | --- |
| `records` | integer | Records that were read: all of the input unless the run stopped at `--max-reads`, or those at the places of `--references` and `--regions`. |
| `stopped_at_max_reads` | boolean | Whether the run stopped because `--max-reads` reads were counted. |
| `not_sampled` | integer | Records outside the share of `--subsample`; 0 without it. |
| `used` | integer | Reads that were counted. |
| `filtered` | object | Reads left out, each under the first reason that applies, in this order. |
| `filtered.unmapped` | integer | Left out for the flag 0x4. |
| `filtered.secondary` | integer | Left out for the flag 0x100. |
| `filtered.supplementary` | integer | Left out for the flag 0x800. |
| `filtered.qc_fail` | integer | Left out for the flag 0x200. |
| `filtered.duplicate` | integer | Left out for the flag 0x400. |
| `filtered.paired` | integer | Left out for the flag 0x1. |
| `filtered.proper_pair` | integer | Left out for the flag 0x2. |
| `filtered.mate_unmapped` | integer | Left out for the flag 0x8. |
| `filtered.reverse` | integer | Left out for the flag 0x10. |
| `filtered.mate_reverse` | integer | Left out for the flag 0x20. |
| `filtered.first` | integer | Left out for the flag 0x40. |
| `filtered.last` | integer | Left out for the flag 0x80. |
| `filtered.without_required_flags` | integer | Left out for lacking a flag of `--require-flags`. |
| `filtered.mapping_quality` | integer | Left out for a mapping quality below `--min-mapq`. |
| `filtered.not_merged` | integer | Left out by `--only-merged`. |
| `filtered.length` | integer | Left out by `--min-length` or `--max-length`. |
| `filtered.no_base_qualities` | integer | Left out for having no base qualities, with `--min-baseq`. |
| `skipped` | object | Reads that passed the filters but could not be counted. |
| `skipped.md_unusable` | integer | The MD tag does not fit the CIGAR or the sequence, and there was no reference. |
| `skipped.past_reference_end` | integer | The read has no usable MD tag and runs past the end of its reference sequence. |
| `skipped.unplaced` | integer | The read is not placed on a reference sequence and has no usable MD tag. |
| `md_replaced_by_reference` | integer | Reads with an unusable MD tag whose reference bases came from the FASTA. |
| `md_differs_from_reference` | integer | Reads with a usable MD tag that gives other bases than the reference given with -r; the bases of the reference were counted |
| `first_mates` | integer | Reads used that were the first read of a pair and were counted as the 5' end of their fragment; 0 with `--pairs` reads |
| `last_mates` | integer | Reads used that were the last read of a pair and were counted as the 3' end of their fragment; 0 with `--pairs` reads |
| `masked` | integer | Reads used with a reference base of `--mask-bed` under their alignment, deleted bases included; 0 without it |

## In `strata[]`

| Key | Value | Meaning |
| --- | --- | --- |
| `name` | string | all, or the values of the group joined with ;. |
| `reads` | integer | Reads that were counted. |
| `reads_forward` | integer | Reads counted on the forward strand; a read of a pair counted as one end of its fragment is on the strand of the fragment. |
| `reads_reverse` | integer | The same on the reverse strand. |
| `length` | object or null | Of the molecule lengths, clipped bases included; null without reads. |
| `length.mean` | number | The mean. |
| `length.median` | number | The median. |
| `length.std_dev` | number | With n - 1 in the denominator; 0 for one read. |
| `length.min` | integer | The smallest. |
| `length.max` | integer | The largest. |
| `damage` | object | The curves C>T and G>A of frequencies.tsv at each end. |
| `damage.{5p,3p}.{C>T,G>A}` | array of numbers or null | One frequency for each position of the window, position 1 first; null where the reference base was not covered. |
| `deamination` | object | The damage of the kind of library in settings.library and settings.treatment at each end: C>T at the 5' end; G>A at the 3' end of a double-stranded library and C>T at that of a single-stranded one. Counted for the reference bases that keep their damage after the treatment: all of them without, those in CpG context after full treatment, and after UDG-half those in CpG context and those at the first position in any context. A base whose context is not known is not counted where only CpG context is. |
| `deamination.{5p,3p}.substitution` | `"C>T"`, `"G>A"` | Reference base and read base on the strand of the molecule. |
| `deamination.{5p,3p}.frequencies` | array of numbers or null | How often the substitution was seen at each position; null where no reference base of it was counted. |
| `pattern` | object | The kind of library that the damage shows, called with the rules and cutoffs of the mode check of pmdshodh 0.4.2, and whether it is that of settings.library and settings.treatment. A call needs at least 500 sites behind every rate it uses and a clear pattern; without, the call and the agreement are null. The call changes nothing that is counted. |
| `pattern.library` | object | Whether the reads look double-stranded or single-stranded. |
| `pattern.library.seen` | `"ds"`, `"ss"`, null | ss where the 3' ends show C>T more than G>A, ds in the mirror case: by 0.005 at least, at least twice as often and with a two-proportion z of at least 5; first at the last base in any context, and where that makes no call at the CpG that ends the molecule. Opposite calls give null. |
| `pattern.library.agrees` | boolean or null | Whether seen is settings.library; null where seen is. |
| `pattern.library.by_cpg` | boolean | Whether the CpG at the 3' end made the call, because the last base in any context made none. |
| `pattern.treatment` | object | Which treatment with UDG the reads look like. |
| `pattern.treatment.seen` | `"none"`, `"half"`, `"full"`, null | From 5' C>T outside CpG context: where that at the first base lies at least 0.04 above the background, half if the excess at the second base is below 0.15 times that at the first, none if above 0.35 times. Otherwise full if the excess at the first base is below 0.02 and C>T at a first base in CpG context is above that outside by 0.02 at least, at least three times as high and with a z of at least 5. null for anything else and for a window of fewer than 25 positions. |
| `pattern.treatment.agrees` | boolean or null | Whether seen is settings.treatment; null where seen is. |
| `pattern.sites` | object | The numbers behind the calls. |
| `pattern.sites.5p_first_c_to_t` | object | C>T at the first base from the 5' end, at Cs outside CpG context. |
| `pattern.sites.5p_second_c_to_t` | object | C>T at the second base from the 5' end, at Cs outside CpG context. |
| `pattern.sites.5p_background_c_to_t` | object | C>T at bases 21 to 25 from the 5' end together, at Cs outside CpG context; no sites with a window of fewer than 25 positions. |
| `pattern.sites.5p_first_cpg_c_to_t` | object | C>T at the first base from the 5' end, at Cs in CpG context. |
| `pattern.sites.3p_last_c_to_t` | object | C>T at the last base, in any context. |
| `pattern.sites.3p_last_g_to_a` | object | G>A at the last base, in any context. |
| `pattern.sites.3p_cpg_c_to_t` | object | C>T at the C of a CpG that ends the molecule: the second base from the 3' end. |
| `pattern.sites.3p_cpg_g_to_a` | object | G>A at the G of a CpG that ends the molecule: the last base. |
| `pattern.sites.{5p_first_c_to_t,5p_second_c_to_t,5p_background_c_to_t,5p_first_cpg_c_to_t,3p_last_c_to_t,3p_last_g_to_a,3p_cpg_c_to_t,3p_cpg_g_to_a}.sites` | integer | Reference bases under an A, C, G or T of the read, both strands together. |
| `pattern.sites.{5p_first_c_to_t,5p_second_c_to_t,5p_background_c_to_t,5p_first_cpg_c_to_t,3p_last_c_to_t,3p_last_g_to_a,3p_cpg_c_to_t,3p_cpg_g_to_a}.changed` | integer | Those of them under the changed base. |
| `pattern.sites.{5p_first_c_to_t,5p_second_c_to_t,5p_background_c_to_t,5p_first_cpg_c_to_t,3p_last_c_to_t,3p_last_g_to_a,3p_cpg_c_to_t,3p_cpg_g_to_a}.rate` | number or null | changed divided by sites; null without sites. |
| `lengths` | object | lengths.tsv: molecules per length, by strand. A read of a pair counted as one end of its fragment adds the length of its fragment if it is the first read of a proper pair, and nothing otherwise, so the counts can add up to fewer than reads\_forward and reads\_reverse. |
| `lengths.{+,-}` | array of pairs | A histogram as [value, count] pairs, smallest value first; values that no read has are left out. |
| `edit_distance` | array of pairs | edit\_distance.tsv: reads per edit distance. |
| `edit_distance_stats` | object or null | Of the edit distances; null without reads. |
| `edit_distance_stats.mean` | number | The mean. |
| `edit_distance_stats.median` | number | The median. |
| `edit_distance_stats.std_dev` | number | With n - 1 in the denominator; 0 for one read. |
| `edit_distance_stats.min` | integer | The smallest. |
| `edit_distance_stats.max` | integer | The largest. |
| `identity` | array of pairs | identity.tsv: reads per identity, the share of the aligned, inserted and deleted bases of a read that are not part of its edit distance, in percent rounded down to tenths. A read without such bases has no identity. |
| `identity_stats` | object or null | Of the identities in percent as identity.tsv has them; null without identities. |
| `identity_stats.mean` | number | The mean. |
| `identity_stats.median` | number | The median. |
| `identity_stats.std_dev` | number | With n - 1 in the denominator; 0 for one read. |
| `identity_stats.min` | number | The smallest. |
| `identity_stats.max` | number | The largest. |
| `counts` | array of objects | counts.tsv: an entry for every end, strand, reference symbol, read symbol and context that was seen at a position of the window, with its count at each position. |
| `counts[].end` | `"5p"`, `"3p"` | The end the positions are counted from. |
| `counts[].strand` | `"+"`, `"-"` | The strand of the read. |
| `counts[].reference` | `"A"`, `"C"`, `"G"`, `"T"`, `"N"`, `"-"` | The reference symbol: a base; N for anything else; - under an inserted base. |
| `counts[].read` | `"A"`, `"C"`, `"G"`, `"T"`, `"N"`, `"-"` | The read symbol: a base; N for anything else; - over a deleted base. |
| `counts[].context` | `"CpG"`, `"nonCpG"`, `"unknown"`, `"."` | For a reference C or G, whether it is in CpG context on the forward strand of the reference, or unknown; . for every other reference symbol. |
| `counts[].counts` | array of integers | One number for each position of the window, position 1 first. |
| `composition` | object | composition.tsv: the read bases at each position, by end and strand. |
| `composition.{5p,3p}.{+,-}.{A,C,G,T,N}` | array of integers | One number for each position of the window, position 1 first. |
| `flanks` | object | composition.tsv at negative positions: the reference bases next to each end of the molecules, by end and strand. None at an end that is clipped. |
| `flanks.{5p,3p}.{+,-}.{A,C,G,T,N}` | array of integers | One number for each reference base next to the end, as many as settings.around, the one next to the end (position -1) first. |
| `keys` | object | The value of the group for each key of `--by`, written as in its name. |
